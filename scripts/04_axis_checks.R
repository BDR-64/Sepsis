# =============================================================================
# 04_axis_checks.R — GATE 1 (artifakt) ve GATE 2 (MS1 head-to-head)
# =============================================================================
# Bu script BAŞARISIZ olursa proje durur/küçülür. Kazanmak için çalıştırılır,
# geçti diye raporlanmak için değil.
# =============================================================================

library(Seurat)
library(yaml)
library(ggplot2)
library(cowplot)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")
OUT <- file.path(DATA_DIR, "gate_results")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

mono <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))
m <- mono@meta.data
results <- list()

# =============================================================================
# GATE 1 — Eksenler artifakt mı?
# =============================================================================
# 1a. skor ~ nCount / nFeature / pct_mito ilişkisi
cor_tab <- do.call(rbind, lapply(c("S_Imm", "S_Meta", "S_TF", "IIRS_R"), function(s) {
  data.frame(score = s,
             r_nCount   = cor(m[[s]], m$nCount_RNA,   method = "spearman"),
             r_nFeature = cor(m[[s]], m$nFeature_RNA, method = "spearman"),
             r_mito     = cor(m[[s]], m$pct_mito,     method = "spearman"))
}))
print(cor_tab)
write.csv(cor_tab, file.path(OUT, "gate1_artifact_correlations.csv"), row.names = FALSE)

# 1b. Artifakt-duyarlılık: skor ~ teknik değişken regresyonu (çıkarım yok, raporlama)
tech_r2 <- sapply(c("S_Imm", "S_Meta", "S_TF", "IIRS_R"), function(s) {
  summary(lm(m[[s]] ~ m$nCount_RNA + m$nFeature_RNA + m$pct_mito))$r.squared
})
cat("Teknik değişkenlerin eksen varyansını açıklaması (R^2):\n")
print(round(tech_r2, 3))
write.csv(data.frame(score = names(tech_r2), tech_R2 = round(tech_r2, 3)),
          file.path(OUT, "gate1_tech_variance.csv"), row.names = FALSE)

# 1c. T/NK negatif kontrolü — modüller monosit-özgül mü?
#     (02'de kaydedilen tüm-hucre objesi varsa; yoksa atlanır ve raporlanır)
neg_ok <- NA
all_obj_path <- file.path(DATA_DIR, "all_cells_qc.rds")
if (file.exists(all_obj_path)) {
  all <- readRDS(all_obj_path)
  lymph <- subset(all, subset = (CD3D > 0 | NKG7 > 0) & LYZ == 0)  # T/NK
  neg_feats <- list(
    IP_pos = cfg$modules$immuno_paralysis_pos,
    glyco  = cfg$modules$glycolysis)
  # UCell API uyumluluğu (v1 UCellScore / v2.14+ AddModuleScore_UCell)
  if (exists("UCellScore", where = asNamespace("UCell"), inherits = FALSE)) {
    lymph <- UCell::UCellScore(lymph, features = neg_feats, name = "UCell_",
                               slots = "data")
  } else {
    lymph <- UCell::AddModuleScore_UCell(lymph, features = neg_feats,
                                         name = "UCell_TmpSfx", slot = "data")
    for (s in names(neg_feats)) {
      colnames(lymph@meta.data)[colnames(lymph@meta.data) ==
                                  paste0(s, "UCell_TmpSfx")] <- paste0("UCell_", s)
    }
  }
  # Beklenti: lenfositlerde IIRS eksenleri DÜŞÜK olmalı (monosit-özgüllük)
  neg_ok <- mean(lymph@meta.data$UCell_IP_pos) <
            mean(m$UCell_IP_pos) * 0.7
}
results$gate1_neg_control_TNK <- neg_ok

gate1_fail <- any(abs(cor_tab$r_nCount)   > cfg$gates$gate1_max_corr_nCount) ||
              any(abs(cor_tab$r_nFeature) > cfg$gates$gate1_max_corr_nCount) ||
              isFALSE(neg_ok)

results$gate1 <- if (gate1_fail) "FAIL — skor artifakt; PROJE DURUR" else "PASS"

# =============================================================================
# GATE 2 — IIRS sadece MS1 mi?
# =============================================================================
ms1_model <- summary(lm(IIRS_R ~ UCell_ms1, data = m))
r2_ms1 <- ms1_model$r.squared
results$ms1_variance_explained <- round(r2_ms1, 3)

# Eksen bağımsızlığı: S_Imm ile S_Meta korelasyonu
r_axes <- cor(m$S_Imm, m$S_Meta, method = "spearman")
results$cor_SImm_SMeta <- round(r_axes, 3)

# PCA: iki modül ayrı eksen oluşturuyor mu? (S_Imm/S_Meta yüklere bak)
pca <- prcomp(m[, c("S_Imm", "S_Meta", "S_TF")], center = TRUE, scale. = TRUE)
pca_load <- round(pca$rotation, 2)
write.csv(pca_load, file.path(OUT, "axis_pca_loadings.csv"))

gate2_pass_var  <- r2_ms1 < cfg$gates$gate2_ms1_variance_explained
gate2_pass_axes <- abs(r_axes) < 0.6 && all(abs(pca_load[, 1]) < 0.95)  # tek-eksen dominance yok

results$gate2 <- if (!gate2_pass_var) {
  "REDÜKSİYON — IIRS, MS1'in alt yapısı; çerçeve değişmeli"
} else if (!gate2_pass_axes) {
  "TEK EKSEN — iki-eksen iddiası desteklenmiyor; eksenler birleştirilir"
} else {
  "PASS — iki eksen bağımsız"
}

# =============================================================================
# Çıktılar
# =============================================================================
# 1. Eksen dağılım figürü (hasta-bazlı)
patient_agg <- aggregate(cbind(S_Imm, S_Meta, S_TF) ~ patient, data = m, FUN = mean)
p1 <- ggplot(patient_agg, aes(S_Imm, S_Meta, label = patient)) +
  geom_point(aes(color = S_TF), size = 4) + geom_text(vjust = -1, size = 3) +
  theme_cowplot() + ggtitle("Hasta-bazlı eksen konumu (hücre bazlı istatistik yok)")
ggsave(file.path(OUT, "axis_scatter_patient.png"), p1, width = 7, height = 5)

# 2. IIRS vs MS1
p2 <- ggplot(m, aes(UCell_ms1, IIRS_R)) +
  geom_point(alpha = 0.15, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
           label = as.expression(bquote(R^2 == .(round(r2_ms1, 2))))) +
  theme_cowplot() + ggtitle("GATE 2: IIRS-R ~ MS1")
ggsave(file.path(OUT, "gate2_iirs_vs_ms1.png"), p2, width = 7, height = 5)

# --- Karar raporu ------------------------------------------------------------
sink(file.path(OUT, "GATE_REPORT.txt"))
cat("IIRS 2.0 — GATE RAPORU\n", format(Sys.time()), "\n\n")
print(cor_tab)
cat("\nGATE 1:", results$gate1, "\n")
cat("  T/NK negatif kontrol:", results$gate1_neg_control_TNK, "\n")
cat("\nGATE 2:", results$gate2, "\n")
cat("  MS1 açıklanan varyans:", results$ms1_variance_explained, "\n")
cat("  Eksen korelasyonu r(S_Imm,S_Meta):", results$cor_SImm_SMeta, "\n")
cat("\nPCA yükleri:\n"); print(pca_load)
sink()

saveRDS(results, file.path(OUT, "gate_results.rds"))
message("\n=== GATE SONUÇLARI ===")
message("GATE 1: ", results$gate1)
message("GATE 2: ", results$gate2)

if (gate1_fail) {
  stop("GATE 1 FAIL — skor artifakt. Pipeline durur; skor tanımı gözden geçirilmeden devam edilmez.")
}
message("Devam edilebilir: 05_regulons/")
