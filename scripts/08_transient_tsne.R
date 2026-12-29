# =============================================================================
# 08_transient_tsne.R — "IIRS-hi geçici durum mu?" doğrulaması
#
# Sabit (tek hesaplanmış) tSNE haritası üzerinde her hastanın T0→T6 değişimini
# izler. Hipotez (07 trajectory sonucu): IIRS-hi, olgunlaşma yolunun ortasında
# girilip-çıkılan geçici durum → hasta-içi zaman içinde işgal oranı ve skor
# kaymalı; terminal/committed durum olsaydı hasta-içi işgal stabil kalırdı.
#
# Veri: monocytes_scored.rds (GSE167363; 5 eşli sepsis hastası + 2 kontrol T0)
#
# Testler (çıkarım birimi = hasta, n=5 eşli):
#   TT-a İşgal kayması: Δ%IIRS-hi ve Δmedyan IIRS_R (T6−T0), her hasta için
#   TT-b Kararlılık: hastalar arası T0 vs T6 işgal korelasyonu (düşük = turnover)
#   TT-c Harita kayması: IIRS-hi hücrelerin tSNE merkez-sapması T0→T6,
#        tüm-hücre kaymasına göre normalize (oran ≈1 → aynı bölge yeniden
#        işgal ediliyor; >>1 → durum haritada yer değiştiriyor)
#   TT-d MS1 kopuşu: hasta×zaman içinde rho(IIRS_R, MS1) gevşek mi?
#
# NOT: Hücreler bireysel olarak T0'dan T6'ya izlenemez (destrüktif örnekleme);
# kanıt population-işgel düzeyindedir. Hücre-bazlı istatistik YASAK,
# rho'lar betimleyicidir.
# =============================================================================

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

DATA_DIR <- Sys.getenv("IIRS_DATA", "smoke_test/real_data")
OUT      <- file.path(DATA_DIR, "transient")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "figs"), showWarnings = FALSE)
set.seed(42)

obj <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))

# --- Sabit tSNE: tüm hücreler, tek koordinat sistemi ------------------------
obj <- RunTSNE(obj, reduction = "harmony", dims = 1:10, seed.use = 42,
               check_duplicates = FALSE)
emb <- Embeddings(obj, "tsne")

df <- data.frame(patient = obj$patient, timepoint = obj$timepoint,
                 outcome = obj$outcome, IIRS_R = obj$IIRS_R,
                 hi = obj$IIRS_R_hi, MS1 = obj$UCell_ms1,
                 S_Imm = obj$S_Imm, S_Meta = obj$S_Meta,
                 t1 = emb[, 1], t2 = emb[, 2])

safe_cor <- function(x, y) {
  if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
}

# --- Hasta × zaman özeti -----------------------------------------------------
pt_sum <- do.call(rbind, lapply(split(df, list(df$patient, df$timepoint),
                                      drop = TRUE), function(d)
  data.frame(patient = d$patient[1], timepoint = d$timepoint[1],
             outcome = d$outcome[1], n = nrow(d),
             pct_hi = mean(d$hi), med_IIRS_R = median(d$IIRS_R),
             med_MS1 = median(d$MS1),
             rho_IIRS_MS1 = safe_cor(d$IIRS_R, d$MS1))))
pt_sum <- pt_sum[order(pt_sum$patient, pt_sum$timepoint), ]
write.csv(pt_sum, file.path(OUT, "transient_patient_timepoint.csv"), row.names = FALSE)

# --- Eşli deltalar (T6 − T0), sadece iki zaman noktası olanlar --------------
paired <- intersect(pt_sum$patient[pt_sum$timepoint == "T0"],
                    pt_sum$patient[pt_sum$timepoint == "T6"])
deltas <- do.call(rbind, lapply(paired, function(p) {
  t0 <- pt_sum[pt_sum$patient == p & pt_sum$timepoint == "T0", ]
  t6 <- pt_sum[pt_sum$patient == p & pt_sum$timepoint == "T6", ]
  data.frame(patient = p, outcome = t0$outcome,
             n_T0 = t0$n, n_T6 = t6$n,
             d_pct_hi = t6$pct_hi - t0$pct_hi,
             d_med_IIRS_R = t6$med_IIRS_R - t0$med_IIRS_R,
             d_med_MS1 = t6$med_MS1 - t0$med_MS1,
             d_rho = t6$rho_IIRS_MS1 - t0$rho_IIRS_MS1)
}))
write.csv(deltas, file.path(OUT, "transient_paired_delta.csv"), row.names = FALSE)

# --- TT-b işgal kararlılığı (hastalar arası T0 vs T6) ------------------------
t0s <- pt_sum[pt_sum$timepoint == "T0" & pt_sum$patient %in% paired, ]
t6s <- pt_sum[pt_sum$timepoint == "T6" & pt_sum$patient %in% paired, ]
t0s <- t0s[order(t0s$patient), ]; t6s <- t6s[order(t6s$patient), ]
stab <- safe_cor(t0s$pct_hi, t6s$pct_hi)

# --- TT-c harita kayması: IIRS-hi merkez-sapması / tüm-hücre kayması ---------
geom <- do.call(rbind, lapply(paired, function(p) {
  d <- df[df$patient == p, ]
  cen_all <- function(dd) c(mean(dd$t1), mean(dd$t2))
  hi0 <- d[d$timepoint == "T0" & d$hi, ]; hi6 <- d[d$timepoint == "T6" & d$hi, ]
  if (nrow(hi0) < 20 || nrow(hi6) < 20)
    return(data.frame(patient = p, ratio = NA_real_, n_hi0 = nrow(hi0), n_hi6 = nrow(hi6)))
  drift_hi  <- dist(rbind(cen_all(hi0), cen_all(hi6)))
  drift_all <- dist(rbind(cen_all(d[d$timepoint == "T0", ]), cen_all(d[d$timepoint == "T6", ])))
  spread    <- sd(c(d$t1, d$t2))
  data.frame(patient = p, ratio = drift_hi / max(drift_all, 1e-6),
             n_hi0 = nrow(hi0), n_hi6 = nrow(hi6),
             drift_hi_norm = drift_hi / spread, drift_all_norm = drift_all / spread)
}))

# --- Figürler ----------------------------------------------------------------
p_facet <- ggplot(df, aes(t1, t2)) +
  geom_point(aes(colour = IIRS_R), size = 0.15, show.legend = TRUE) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_colour_gradient2(low = "blue", mid = "grey80", high = "red", midpoint = 0) +
  theme_void() + labs(title = "Sabit tSNE — IIRS_R, T0 vs T6")
ggsave(file.path(OUT, "figs", "tsne_iirs_timepoint.png"), p_facet,
       width = 12, height = 6, dpi = 150)

p_grid <- ggplot(df[df$patient %in% paired, ], aes(t1, t2)) +
  geom_point(aes(colour = IIRS_R), size = 0.1, show.legend = FALSE) +
  facet_grid(patient ~ timepoint) +
  scale_colour_gradient2(low = "blue", mid = "grey80", high = "red", midpoint = 0) +
  theme_void() + labs(title = "Sabit tSNE — hasta × zaman (5 eşli sepsis)")
ggsave(file.path(OUT, "figs", "tsne_patient_grid.png"), p_grid,
       width = 10, height = 14, dpi = 150)

p_slope <- ggplot(pt_sum[pt_sum$patient %in% paired, ],
                  aes(timepoint, pct_hi, group = patient, colour = patient)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "Hasta-içi IIRS-hi işgali T0→T6 (geçici = büyük kaymalar)",
       y = "% IIRS-hi monosit") + theme_bw()
ggsave(file.path(OUT, "figs", "pct_hi_slope.png"), p_slope, width = 8, height = 6, dpi = 150)

# --- Rapor -------------------------------------------------------------------
sink(file.path(OUT, "transient_summary.txt"))
cat("IIRS GEÇİCİ DURUM DOĞRULAMASI — sabit tSNE, hasta-içi T0→T6", format(Sys.time()), "\n\n")
cat("Hasta×zaman özeti:\n"); print(pt_sum, row.names = FALSE)
cat("\nEşli deltalar (T6−T0):\n"); print(deltas, row.names = FALSE)
cat("\nMedyanlar (5 eşli hasta): d_pct_hi =", round(median(deltas$d_pct_hi), 3),
    "| d_med_IIRS_R =", round(median(deltas$d_med_IIRS_R), 3),
    "| d_med_MS1 =", round(median(deltas$d_med_MS1), 3),
    "| d_rho(IIRS,MS1) =", round(median(deltas$d_rho), 3), "\n")
cat("Yönü değişen hasta sayısı (işgal): ↑", sum(deltas$d_pct_hi > 0),
    "/ ↓", sum(deltas$d_pct_hi < 0), "\n")
cat("TT-b T0-vs-T6 işgal korelasyonu (hastalar arası):", round(stab, 3), "\n")
cat("\nTT-c harita kayması (IIRS-hi merkez drifti / tüm-hücre drifti):\n")
print(geom, row.names = FALSE)
cat("\nDüşük hücreli stratumlar (n<300) dikkat:\n")
print(pt_sum[pt_sum$n < 300, c("patient", "timepoint", "n")], row.names = FALSE)
cat("\nSINIR: bireysel hücre T0'da izlenemez (destrüktif örnekleme);\n")
cat("kanıt popülasyon-işgal düzeyindedir; çıkarım n=5 hasta ile betimleyicidir.\n")
sink()

cat(readLines(file.path(OUT, "transient_summary.txt")), sep = "\n")
cat("\n08 tamam. Çıktılar:", OUT, "\n")
