# =============================================================================
# 05b_decoupleR.R — CollecTRI TF aktivitesi (pySCENIC çapraz doğrulama)
# =============================================================================
# Kural: pySCENIC (de novo, ifade+motif) ile CollecTRI (curated prior)
#   - UYUŞURLARSA: TF aktivitesi iddiası iki bağımsız metodolojik destek alır
#     (yine de "mekanizma" değil, "aktivite öngörüsü" olarak raporlanır)
#   - UYUŞMAZLARSA: bu bir BULGUDUR; ikisi de tek başına raporlanır,
#     hiçbirine "kanıt" denmez.
# =============================================================================

library(Seurat)
library(decoupleR)
library(yaml)
library(dplyr)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")
OUT <- file.path(DATA_DIR, "regulons")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

mono <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))

# --- CollecTRI ağı ----------------------------------------------------------
net <- get_collectri(organism = "human", split_complexes = FALSE)

TFs_FOCUS <- c("HIF1A", "STAT3", "CEBPB", "IRF7", "NFKB1", "CIITA")

# --- TF aktivitesi (ulm; tek-hücre için önerilen deterministik yöntem) -------
mat <- GetAssayData(mono, layer = "data")
acts_raw <- run_ulm(mat = mat, net = net, .source = "source", .target = "target",
                    .mor = "mor", .times = 1, minsize = 5)

# Collector sürüm-güvenli: get_neiw varsa onu kullan, yoksa koşullu ortalama
if ("get_neiw" %in% getNamespaceExports("decoupleR")) {
  acts <- get_neiw(acts_raw, net = net, .source = "source", .target = "target",
                   .mor = "mor", minsize = 5)
} else {
  acts <- stats::aggregate(score ~ condition + source, data = acts_raw,
                           FUN = mean)
}

acts_mat <- acts |>
  tidyr::pivot_wider(id_col = "condition", names_from = "source",
                     values_from = "score") |>
  tibble::column_to_rownames("condition")
acts_mat <- acts_mat[colnames(mono), , drop = FALSE]   # hücre sırası hizası
mono <- AddMetaData(mono, metadata = acts_mat)

# --- pySCENIC çıktısıyla karşılaştırma --------------------------------------
scenic_path <- file.path(OUT, "target_tf_activity.csv")
if (file.exists(scenic_path)) {
  scenic <- read.csv(scenic_path, row.names = 1)   # hücre x TF AUC
  common <- intersect(colnames(scenic),
                      intersect(TFs_FOCUS, colnames(mono@meta.data)))
  if (length(common) == 0) {
    warning("Ortak TF yok — çapraz doğrulama yapılamadı (raporda BELİRTİLMELİ)")
    conc_tab <- NULL
  } else {
    conc <- sapply(common, function(tf) {
      sc <- scenic[colnames(mono), tf]
      cor(sc, mono@meta.data[, tf], method = "spearman", use = "complete.obs")
    })
    conc_tab <- data.frame(TF = common, scenic_vs_collectri_r = round(conc, 3))
    print(conc_tab)
    write.csv(conc_tab, file.path(OUT, "tf_concordance.csv"), row.names = FALSE)
  }
} else {
  warning("pySCENIC çıktısı yok — çapraz doğrulama atlandı (raporda BELİRTİLMELİ)")
  conc_tab <- NULL
}

# --- CIITA aktivitesinin IIRS-R ile ilişkisi (ana mekanizmatik test) --------
m <- mono@meta.data
if ("CIITA" %in% colnames(m)) {
  ci_test <- cor.test(m$CIITA, m$IIRS_R, method = "spearman")
  cat(sprintf("CIITA aktivitesi ~ IIRS-R: rho = %.3f, p = %.2e\n",
              ci_test$estimate, ci_test$p.value))
  # hasta-bazlı (çıkarım birimi hasta!)
  agg <- aggregate(cbind(CIITA, IIRS_R, S_Imm, S_Meta) ~ patient, data = m, FUN = mean)
  ci_patient <- cor.test(agg$CIITA, agg$IIRS_R, method = "spearman")
  cat(sprintf("Hasta-bazlı: rho = %.3f, p = %.2e (n = %d hasta)\n",
              ci_patient$estimate, ci_patient$p.value, nrow(agg)))
  write.csv(agg, file.path(OUT, "patient_level_tf_iirs.csv"), row.names = FALSE)
}

saveRDS(mono, file.path(DATA_DIR, "monocytes_scored_tf.rds"))
message("05 tamam. Sonraki: Rscript 06_bulk_validation.R")
