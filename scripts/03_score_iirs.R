# =============================================================================
# 03_score_iirs.R — UCell tabanlı eksen skorları (IIRS-R)
# =============================================================================
# Formül:
#   S_Imm = z(UCell(IP_pos))  - z(UCell(IP_neg))
#   S_Meta= z(UCell(Glycolysis)) - z(UCell(OXPHOS))
#   S_TF  = z(mean TF_high)   - z(UCell(CIITA))   [decoupleR gelene kadar proxy]
#   IIRS-R = (S_Imm + S_Meta + S_TF)/3,  at-least-k kesişim kuralı ile IIRS-R^hi
#
# Z-dönüşümü dataset içindedir (cross-dataset transferde tanım SABİT kalır,
# sadece uygulama yeniden z'lenir — kayıt tutulur).
# Duyarlılık: AUCell ve AddModuleScore AYRI hesaplanır, asla birincil değildir.
# =============================================================================

library(Seurat)
library(UCell)
library(yaml)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")

mono <- readRDS(file.path(DATA_DIR, "monocytes_reclustered.rds"))

mod <- cfg$modules

# --- UCell skorları (birincil yöntem) ---------------------------------------
# Negatif modüller de UCell ile skorlanır, sonra işaret çevrilir:
# rank-tabanlı skor güvenilir şekilde -1..1 ölçeğinde değildir, bu yüzden
# z-dönüşümü sonrası çıkarma yapılır.
features <- list(
  IP_pos   = mod$immuno_paralysis_pos,
  IP_neg   = mod$immuno_paralysis_neg,
  glyco    = mod$glycolysis,
  oxphos   = mod$oxphos,
  tf_high  = mod$tf_high,
  ms1      = cfg$reference_signatures$ms1,
  hla_low  = cfg$reference_signatures$hla_dr_low,
  ifn      = cfg$artifact_checks$interferon,
  stress   = cfg$artifact_checks$stress
)

# UCell API uyumluluğu: v1'de UCellScore(features=..., slots=...), v2.14+'da
# AddModuleScore_UCell(features=..., slot=...) ve sütun adı EK olarak yazılır
# ("IP_pos" + name). Çıktıyı her iki sürümde de "UCell_<set>"e normalize eder.
ucell_score <- function(obj, feats, name_prefix = "UCell_", ncores = 4) {
  if (exists("UCellScore", where = asNamespace("UCell"), inherits = FALSE)) {
    return(UCell::UCellScore(obj, features = feats, name = name_prefix,
                             slots = "data", ncores = ncores))
  }
  tmp <- paste0(name_prefix, "TmpSfx")
  obj <- UCell::AddModuleScore_UCell(obj, features = feats, name = tmp,
                                     slot = "data", ncores = ncores)
  for (set in names(feats)) {
    old <- paste0(set, tmp)
    stopifnot(old %in% colnames(obj@meta.data))
    colnames(obj@meta.data)[colnames(obj@meta.data) == old] <-
      paste0(name_prefix, set)
  }
  obj
}

mono <- ucell_score(mono, features, ncores = 4)

# --- Duyarlılık: AUCell + AddModuleScore ------------------------------------
# AUCell
suppressPackageStartupMessages(library(AUCell))
expr_mat <- GetAssayData(mono, layer = "data")
auc_cells <- AUCell_buildRankings(expr_mat, plotStats = FALSE, splitByBlocks = TRUE)
auc <- AUCell_calcAUC(features, auc_cells, aucMaxRank = ceiling(0.05 * nrow(expr_mat)))
auc_df <- as.data.frame(t(getAUC(auc)))
colnames(auc_df) <- paste0("AUC_", names(features))
mono@meta.data <- cbind(mono@meta.data,
                        auc_df[colnames(mono), , drop = FALSE])  # hücre sırası hizası
# AddModuleScore (Seurat v5)
# Not: AddModuleScore, kontrol genlerini aynı ifade-bucket'ından örnekler;
# küçük gen evrenlerinde (sentetik test) bucket < control.size olabilir →
# control.size kademeli düşürülür.
ams_feats <- lapply(features, intersect, rownames(mono))
for (cs in c(100, 50, 25, 10)) {
  ok <- tryCatch({
    mono <- AddModuleScore(mono, features = ams_feats, name = "AMS_",
                           seed = cfg$seed, control.size = cs)
    TRUE
  }, error = function(e) FALSE)
  if (ok) break
}

# --- Eksen skorları ---------------------------------------------------------
zscale <- function(x) as.numeric(scale(x))  # within-dataset

# CIITA tek başına skorlanır (tek "düşük" hedef, modül değil):
mono <- ucell_score(mono, list(CIITA = "CIITA"))

m <- mono@meta.data   # tek seferde tüm sütunlar mevcut
m$S_Imm  <- zscale(m$UCell_IP_pos)  - zscale(m$UCell_IP_neg)
m$S_Meta <- zscale(m$UCell_glyco)   - zscale(m$UCell_oxphos)
m$S_TF   <- zscale(m$UCell_tf_high) - zscale(m$UCell_CIITA)

m$IIRS_R <- rowMeans(m[, c("S_Imm", "S_Meta", "S_TF")])

# --- Kesişim kuralı (at-least-k) --------------------------------------------
thr <- if (cfg$scoring$intersection_rule$threshold == "q75") {
  apply(m[, c("S_Imm", "S_Meta", "S_TF")], 2, quantile, 0.75)
} else {
  apply(m[, c("S_Imm", "S_Meta", "S_TF")], 2, median)
}
n_above <- rowSums(sweep(m[, c("S_Imm", "S_Meta", "S_TF")], 2, thr, `>`))
m$IIRS_R_hi <- n_above >= cfg$scoring$intersection_rule$min_axes

mono@meta.data <- m

# --- Raplanabilirlik: hasta-bazlı özet (hücre bazlı istatistik YOK) ---------
patient_summary <- aggregate(
  cbind(S_Imm, S_Meta, S_TF, IIRS_R) ~ patient + dataset + role,
  data = m, FUN = function(x) round(mean(x), 3)
)
pct_by_patient <- 100 * tapply(m$IIRS_R_hi, m$patient, mean)
patient_summary$pct_IIRS_hi <- round(pct_by_patient[patient_summary$patient], 1)
write.csv(patient_summary, file.path(DATA_DIR, "iirs_patient_summary.csv"),
          row.names = FALSE)

saveRDS(mono, file.path(DATA_DIR, "monocytes_scored.rds"))

# --- pySCENIC için h5ad export (05 adımı buna ihtiyaç duyar) ----------------
h5ad_path <- file.path(DATA_DIR, "monocytes_scored.h5ad")
if (requireNamespace("zellkonverter", quietly = TRUE)) {
  zellkonverter::writeH5AD(as.SingleCellExperiment(mono), h5ad_path)
} else {
  message("zellkonverter yok: 05 öncesi h5ad export GEREKLİ ",
          "(install.packages zellkonverter veya SeuratDisk)")
}

message("03 tamam. Çıktılar: iirs_patient_summary.csv")
message("Sonraki: Rscript 04_axis_checks.R  (GATE 1-2 burada)")
