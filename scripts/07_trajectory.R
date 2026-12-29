# =============================================================================
# 07_trajectory.R — Alternatif hipotez testi:
#   IIRS monositleri = acil miyelopoieztan olgunlaşmamış monosit zinciri
#   (CD34⁺ → VSIG4⁺ → MS1 → IIRS) mi, yoksa bağımsız regülasyon durumu mu?
#
# Veri: 03'ün çıktısı monocytes_scored.rds (GSE167363 pilot, 14.841 monosit,
#       harmony embedding, batch=patient düzeltilmiş)
# Araç: slingshot (MST + PrinCurve; R/Bioconductor)
#
# Testler:
#   T1 Pseudotime sıralaması: immatür (FCN1/VCAN) → inflamatuar (S100A8) →
#      MS1 → IIRS zinciri pseudotime boyunca monoton mu? (hasta-bazlı Spearman)
#   T2 Branch: IIRS tek bir lineage'in terminal ucunda mı, yoksa geçici/
#      dağılmış bir durum mu? (IIRS_R_hi × lineage × PT-sertifikat)
#   T3 Sürücü dinamikleri: JUN/EGR1/EPAS1 pseudotime boyunca kademeli mi
#      yükselir, yoksa yalnızca son %10'da mı sıçrar?
#   T4 Artifakt kontrol: PT ile nCount/UCell_stress korelasyonu (GATE 1 ruhu)
#
# Çıktılar (IIRS_DATA/trajectory/):
#   traj_pseudotime.csv   — hücre bazlı (betimleyici)
#   traj_patient_rho.csv  — hasta × değişken Spearman (çıkarım birimi)
#   traj_cluster_order.csv— küme medyanları PT sırasına göre
#   traj_summary.txt      — karar raporu
#   figs: traj_embedding.png, traj_dynamics.png
#
# NOT: CD34 bu kohortta %0.1 pozitif (PBMC'de beklenen) → zincirin "HSPC"
# halkası burada DOĞRULANAMAZ; kök, en immatür mevcut durum (VCAN/FCN1-high
# küme) olarak seçilir. Bu sınır raporda açıkça belirtilir.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(slingshot); library(ggplot2)
})

DATA_DIR <- Sys.getenv("IIRS_DATA", "smoke_test/real_data")
OUT      <- file.path(DATA_DIR, "trajectory")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "figs"), showWarnings = FALSE)

set.seed(42)
obj <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))
mat <- GetAssayData(obj, assay = "RNA", layer = "data")
emb <- Embeddings(obj, "harmony")[, 1:10]
cl  <- as.character(obj$RNA_snn_res.0.4)

# --- Kök küme: en immatür (VCAN+FCN1 yüksek) --------------------------------
imm <- (mat["VCAN", ] + mat["FCN1", ]) / 2
imm_by_cl <- tapply(imm, cl, median)
root <- names(which.max(imm_by_cl))
message("Kök küme: ", root, " (medyan immature skoru ", round(max(imm_by_cl), 3), ")")

# --- T1: slingshot pseudotime ----------------------------------------------
sl <- slingshot(emb, clusterLabels = cl, start.clus = root)
pt_mat  <- slingPseudotime(sl)
lineage <- apply(pt_mat, 1, function(x) { w <- which(!is.na(x)); if (length(w)) w[which.min(x[w])] else NA })
# hücrenin atandığı lineage = en küçük (ilk) pseudozamanı veren lineage
pt <- pt_mat[cbind(seq_len(nrow(pt_mat)), lineage)]
# lineage içindeki normalize PT (terminal=1) — terminal testi için
pt_norm <- numeric(length(pt))
for (k in seq_len(ncol(pt_mat))) {
  ii <- which(lineage == k & !is.na(pt_mat[, k]))
  r <- range(pt_mat[ii, k]); pt_norm[ii] <- (pt_mat[ii, k] - r[1]) / diff(r)
}

cat("Bulunan lineage sayısı:", ncol(pt_mat), "\n")
for (k in seq_len(ncol(pt_mat)))
  cat(sprintf("  Lineage %d: %d hücre, PT %.1f–%.1f\n", k, sum(lineage == k, na.rm = TRUE),
              min(pt_mat[, k], na.rm = TRUE), max(pt_mat[, k], na.rm = TRUE)))

# --- Hücre-bazlı tablo -------------------------------------------------------
df <- data.frame(
  patient = obj$patient, cluster = cl, lineage = lineage, PT = pt, PT_norm = pt_norm,
  S_Imm = obj$S_Imm, S_Meta = obj$S_Meta, S_TF = obj$S_TF,
  IIRS_R = obj$IIRS_R, IIRS_R_hi = obj$IIRS_R_hi,
  UCell_ms1 = obj$UCell_ms1, UCell_stress = obj$UCell_stress,
  nCount = obj$nCount_RNA,
  VSIG4 = mat["VSIG4", ], CD177 = mat["CD177", ], RETN = mat["RETN", ],
  ALPL = mat["ALPL", ], S100A8 = mat["S100A8", ],
  FCN1 = mat["FCN1", ], VCAN = mat["VCAN", ],
  JUN = mat["JUN", ], EGR1 = mat["EGR1", ], EPAS1 = mat["EPAS1", ], HIF1A = mat["HIF1A", ]
)

# --- T1: hasta bazlı Spearman (çıkarım birimi = hasta) ----------------------
vars <- c("UCell_ms1", "IIRS_R", "S_Imm", "S_Meta", "S_TF",
          "VSIG4", "CD177", "RETN", "ALPL", "S100A8", "FCN1", "VCAN",
          "JUN", "EGR1", "EPAS1", "HIF1A",
          "UCell_stress", "nCount")
# sabit değişkenlerde (sd=0) cor NA döner — susturulmuş güvenli sarmalayıcı
safe_cor <- function(x, y) {
  if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
}
rho <- do.call(rbind, lapply(split(df, df$patient), function(d)
  sapply(vars, function(v) safe_cor(d$PT, d[[v]]))))
write.csv(rho, file.path(OUT, "traj_patient_rho.csv"))

med_rho <- apply(rho, 2, median, na.rm = TRUE)
pos_cons <- colSums(rho > 0, na.rm = TRUE)   # kaç hastada pozitif
n_valid  <- colSums(!is.na(rho))

# --- Küme medyanları (zincir sıralaması görselleştirmesi) -------------------
cl_order <- do.call(rbind, lapply(split(df, df$cluster), function(d)
  data.frame(cluster = d$cluster[1], n = nrow(d),
             PT = median(d$PT), immature = median((d$VCAN + d$FCN1) / 2),
             S100A8 = median(d$S100A8), ms1 = median(d$UCell_ms1),
             IIRS_R = median(d$IIRS_R), VSIG4 = median(d$VSIG4))))
cl_order <- cl_order[order(cl_order$PT), ]
write.csv(cl_order, file.path(OUT, "traj_cluster_order.csv"), row.names = FALSE)
rho_cluster <- safe_cor(cl_order$PT, cl_order$IIRS_R)

# --- T2: IIRS terminal mi? ---------------------------------------------------
cat("IIRS_R_hi hücrelerin lineage dağılımı:\n")
print(table(df$lineage[df$IIRS_R_hi]))
cat("IIRS_R_hi oranı, PT çeyreklerine göre (hücre-bazlı betimleyici):\n")
q <- cut(df$PT_norm, breaks = quantile(df$PT_norm, na.rm = TRUE), include.lowest = TRUE)
print(round(tapply(df$IIRS_R_hi, q, mean), 3))
# dominant lineage içi terminal testi
dom_lin <- as.numeric(names(which.max(table(df$lineage))))
in_dom <- df$lineage == dom_lin
rho_term <- safe_cor(df$PT_norm[in_dom], df$IIRS_R[in_dom])

# --- T3: sürücü dinamikleri — kademeli mi, son-sıçrama mı? ------------------
decile <- cut(pt_norm, breaks = seq(0, 1, 0.1), include.lowest = TRUE)
genes <- c("JUN", "EGR1", "EPAS1", "HIF1A", "S100A8", "RETN", "VSIG4", "FCN1", "VCAN")
dyn <- do.call(rbind, lapply(genes, function(g)
  as.numeric(tapply(df[[g]], decile, mean))))
rownames(dyn) <- genes
colnames(dyn) <- paste0("PT", seq(10))
write.csv(dyn, file.path(OUT, "traj_dynamics_deciles.csv"))
# son-sıçrama metriği: son dilim ortalaması / ilk 9 dilim ortalaması
jump <- dyn[, "PT10"] / apply(dyn[, 1:9], 1, mean)

# --- Figürler ---------------------------------------------------------------
df$harmony_1 <- emb[, 1]; df$harmony_2 <- emb[, 2]
write.csv(df, file.path(OUT, "traj_pseudotime.csv"), row.names = FALSE)
p1 <- ggplot(df, aes(harmony_1, harmony_2)) +
  geom_point(aes(colour = PT), size = 0.3) + theme_void() +
  labs(title = "Pseudotime (slingshot)")
p2 <- ggplot(df, aes(harmony_1, harmony_2)) +
  geom_point(aes(colour = IIRS_R), size = 0.3) + theme_void() +
  labs(title = "IIRS_R")
p3 <- ggplot(df, aes(harmony_1, harmony_2)) +
  geom_point(aes(colour = UCell_ms1), size = 0.3) + theme_void() +
  labs(title = "MS1")
for (nm in c("p1", "p2", "p3")) {
  png(file.path(OUT, "figs", paste0("traj_", nm, ".png")), width = 800, height = 700)
  print(get(nm)); dev.off()
}

png(file.path(OUT, "figs", "traj_dynamics.png"), width = 1100, height = 800)
matplot(t(dyn), type = "l", lty = 1, xlab = "Pseudotime decil", ylab = "Ort. ifade/skor",
        main = "Pseudotime boyunca dinamikler", col = 1:9)
legend("topright", legend = rownames(dyn), col = 1:9, lty = 1, cex = 0.7)
dev.off()

# --- Karar raporu ------------------------------------------------------------
sink(file.path(OUT, "traj_summary.txt"))
cat("IIRS TRAJECTORY — Alternatif hipotez raporu", format(Sys.time()), "\n\n")
cat("Kök küme:", root, "| lineage sayısı:", ncol(pt_mat), "\n\n")
cat("T1 PERSATUAN (medyan hasta-bazlı rho | + kaç hasta | kaçı geçerli):\n")
print(round(rbind(med_rho = med_rho, n_pos = pos_cons, n_valid = n_valid)[, c("UCell_ms1", "IIRS_R", "S_Imm",
      "S100A8", "VSIG4", "FCN1", "VCAN", "RETN", "CD177", "JUN", "EGR1", "EPAS1", "HIF1A")], 3))
cat("\nKüme-medyan zincir sıralaması (PT'ye göre artan):\n"); print(cl_order, row.names = FALSE)
cat("\nKüme düzeyi rho(PT, IIRS_R):", round(rho_cluster, 3), "\n")
cat("\nT2 BRANCH: dominant lineage", dom_lin, "| lineage-içi rho(PT_norm, IIRS_R) =",
    round(rho_term, 3), "\n")
cat("IIRS_R_hi oranı PT çeyreklerinde (Q1→Q4):",
    paste(round(tapply(df$IIRS_R_hi, q, mean), 3), collapse = " → "), "\n")
cat("\nT3 SÜRÜCÜLER (PT10/PT1-9 oranı; >1.5 = son-sıçrama, 1±0.2 = kademeli):\n")
print(round(jump, 2))
cat("\nT4 ARTİFAKT: medyan rho(PT, nCount) =", round(med_rho["nCount"], 3),
    ", rho(PT, UCell_stress) =", round(med_rho["UCell_stress"], 3), "\n")
cat("\nSINIR: CD34 %0.1 pozitif → HSPC→monosit halkası bu kohortta test edilemez.\n")
sink()

cat(readLines(file.path(OUT, "traj_summary.txt")), sep = "\n")
cat("\n07 tamam. Çıktılar:", OUT, "\n")
