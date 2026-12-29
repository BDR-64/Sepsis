# =============================================================================
# 09_bulk_bootstrap.R — GSE65682 bulk validasyonu: skorların yeniden türetimi,
#   Table 6 nokta tahminleri, hasta düzeyi bootstrap GA'ları, kalibrasyon/Brier
# =============================================================================
# AMAÇ (hakem yanıtı): Table 6'daki nokta tahminleri ile bootstrap güven
# aralıkları AYNI fitden gelmelidir. Bu script skorları ham series matrix'ten
# yeniden türetir, tüm nokta tahminlerini o fit üzerinden hesaplar ve GA'ları
# aynı fit fonksiyonuyla 2.000 hasta düzeyi resample'da üretir.
#
# Girdiler (IIRS_DATA/raw):
#   GSE65682_series_matrix.txt.gz  — ifade + !Sample_characteristics_ch1
#   GPL13667.soft.gz               — U219 prob → Gene Symbol (düz metin SOFT)
#
# Çıktılar (ms_preview/results/tables/):
#   gse65682_table6_point_estimates.csv — Table 6 nokta tahminleri (tek fit)
#   gse65682_bootstrap_ci.csv           — nokta + SE + %95 persentil GA
#   gse65682_calibration_deciles.csv    — kalibrasyon onluk dilimleri (in-sample)
#   gse65682_calibration_deciles_oob.csv— OOB ortalaması üzerinden dilimler
#                                         (Figure 6B; Table 6 ile aynı temel)
#   refit479_sensitivity.csv            — n=479 içinde yeniden standardizasyon
#
# Kullanım:
#   cd pipeline && Rscript 09_bulk_bootstrap.R
#   IIRS_DATA=/yol/real_data Rscript 09_bulk_bootstrap.R
#
# NOT: Panel 23 genden oluşur; U219/GPL13667 2009 annotasyonunda SLC2A3,
# S100A9 ve CIITA yoktur → 20/23 gen kullanılır (coverage çıktıda raporlanır).
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(pROC); library(survival)
})

## ---- proje kökü: bu dosyanın konumundan türetilir ---------------------------
args_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- Sys.getenv("IIRS_PROJECT", if (length(args_file)) {
  normalizePath(file.path(dirname(args_file[1]), ".."))
} else normalizePath(".."))
DATA_DIR <- Sys.getenv("IIRS_DATA", file.path(root, "smoke_test/real_data"))
raw  <- file.path(DATA_DIR, "raw")
outd <- file.path(root, "ms_preview/results/tables")
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
set.seed(42)
B <- 2000

## ---- panel tanımları (dondurulmuş) -----------------------------------------
GLYC   <- c("SLC2A1","SLC2A3","HK2","PFKP","ALDOA","GAPDH","PGK1","PKM","LDHA","HIF1A")
ALARM  <- c("S100A8","S100A9","S100A12","HMGB1","NAMPT","IL1B","CLEC5A")
NEGREG <- c("CD274","HAVCR2","IL10","TGFB1","SOCS3","TNFAIP3")
IIRS   <- unique(c(GLYC, ALARM, NEGREG))
MS1    <- c("RETN","ALPL","CD177","ANXA3","ARG1","IL1R2","S100A12","S100A8","S100A9",
            "MMP8","LCN2","PADI4")
MHCII  <- c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74","CIITA")

## ---- platform annotasyonu (düz metin SOFT) ---------------------------------
hdrl <- readLines(file.path(raw, "GPL13667.soft.gz"), n = 22900, warn = FALSE)
b <- grep("^!platform_table_begin", hdrl)
plt <- fread(cmd = sprintf("sed -n '%d,74000p' '%s'", b + 1, file.path(raw, "GPL13667.soft.gz")),
             sep = "\t", header = TRUE, fill = TRUE, quote = "")
plt <- as.data.frame(plt[, c("ID", "Gene Symbol")])
names(plt) <- c("probe", "symbol")
plt$symbol <- trimws(sub("\\s*///.*$", "", as.character(plt$symbol)))
# U219 2009 annotasyonu HIF-1α transkriptini PKM2 olarak adlandırır → PKM
plt$symbol <- ifelse(plt$symbol == "PKM2", "PKM", plt$symbol)
plt <- plt[!is.na(plt$symbol) & plt$symbol != "" & plt$symbol != "---", ]
plt <- plt[!duplicated(plt$probe), ]

## ---- series matrix ---------------------------------------------------------
con <- file(file.path(raw, "GSE65682_series_matrix.txt.gz"), "r")
hdr <- readLines(con, n = 90, warn = FALSE); close(con)
tb <- grep("^!series_matrix_table_begin", hdr)
ex <- fread(cmd = sprintf("gzip -dc '%s'", file.path(raw, "GSE65682_series_matrix.txt.gz")),
            skip = tb, header = TRUE, sep = "\t", quote = "", showProgress = FALSE)
ex <- as.data.frame(ex)
ex[[1]] <- gsub('"', "", as.character(ex[[1]]))
names(ex) <- gsub('"', "", names(ex))
rownames(ex) <- ex[[1]]; ex <- ex[, -1, drop = FALSE]
ex <- ex[!grepl("^!", rownames(ex)), , drop = FALSE]
ex[] <- lapply(ex, function(x) suppressWarnings(as.numeric(as.character(x))))
cat("arrays:", ncol(ex), "probes:", nrow(ex), "\n")

get_char <- function(key) {
  out <- rep(NA_character_, ncol(ex))
  for (ln in grep("^!Sample_characteristics_ch1\t", hdr, value = TRUE)) {
    cells <- gsub("\r", "", gsub('"', "", strsplit(ln, "\t")[[1]][-1]))
    hit <- grepl(paste0("^", key, ":"), cells)
    if (any(hit)) out[hit] <- sub(paste0("^", key, ":\\s*"), "", cells[hit])
  }
  out
}
ph <- data.frame(
  gsm    = gsub("\r", "", gsub('"', "", strsplit(grep("^!Sample_geo_accession", hdr, value = TRUE), "\t")[[1]][-1])),
  age    = suppressWarnings(as.numeric(get_char("age"))),
  gender = get_char("gender"),
  mort   = suppressWarnings(as.numeric(get_char("mortality_event_28days"))),
  tte    = suppressWarnings(as.numeric(get_char("time_to_event_28days"))),
  stringsAsFactors = FALSE
)
ph <- ph[match(names(ex), ph$gsm), ]

## ---- prob → gen sembolü toplama, per-gene z-mean ---------------------------
k <- plt[plt$symbol %in% unique(c(IIRS, MS1, MHCII)) & plt$probe %in% rownames(ex), ]
m <- data.matrix(ex[k$probe, , drop = FALSE])
agg <- t(sapply(split(seq_len(nrow(m)), k$symbol), function(ix) colMeans(m[ix, , drop = FALSE])))
all_genes <- unique(c(IIRS, MS1, MHCII))
used <- all_genes[all_genes %in% rownames(agg)]
cat("genes mapped:", length(used), "/", length(all_genes),
    "| IIRS panel:", length(intersect(IIRS, rownames(agg))), "/", length(IIRS),
    " missing:", paste(setdiff(all_genes, rownames(agg)), collapse = ", "), "\n")

## Skor bloğu: verilen örnek sütunları İÇİNDE per-gene z-mean + rezidü.
## refit479 duyarlılığı bu fonksiyonu yalnız 479 sütunla çağırır.
score_block <- function(cols) {
  mb <- data.matrix(ex[k$probe, cols, drop = FALSE])
  ag <- t(sapply(split(seq_len(nrow(mb)), k$symbol),
                 function(ix) colMeans(mb[ix, , drop = FALSE])))
  zm <- function(panel) {
    p <- intersect(panel, rownames(ag))
    colMeans(t(scale(t(ag[p, , drop = FALSE]))))
  }
  s <- data.frame(IIRS_raw = zm(IIRS), MS1 = zm(MS1), MHCII = zm(MHCII),
                  row.names = cols)
  s$IIRS_resid <- resid(lm(IIRS_raw ~ MS1 + MHCII, data = s))
  s
}
sc <- score_block(names(ex))
r2_all <- summary(lm(IIRS_raw ~ MS1 + MHCII, data = sc))$r.squared
rho_raw  <- cor(sc$IIRS_raw,  sc$MS1, method = "spearman")
rho_res  <- cor(sc$IIRS_resid, sc$MS1, method = "spearman")
cat(sprintf("R2 all arrays %.4f | rho raw %.3f resid %.3f\n", r2_all, rho_raw, rho_res))

d <- cbind(ph, sc[names(ex), ])
d <- d[!is.na(d$mort) & !is.na(d$age) & !is.na(d$gender) & !is.na(d$MS1), ]
d$male <- as.numeric(d$gender == "male")
cat("complete cases:", nrow(d), "deaths:", sum(d$mort == 1), "\n")

## ---- model yardımcıları (nokta VE bootstrap aynı fonksiyonları kullanır) ---
fit_models <- function(dat) list(
  base = glm(mort ~ age + male + MS1 + MHCII, data = dat, family = binomial),
  full = glm(mort ~ age + male + MS1 + MHCII + IIRS_resid, data = dat, family = binomial))
auc2 <- function(f, dat) c(base = as.numeric(auc(dat$mort, fitted(f$base))),
                           full = as.numeric(auc(dat$mort, fitted(f$full))))
idi <- function(f, dat) {
  pb <- fitted(f$base); pf <- fitted(f$full); y <- dat$mort
  (mean(pf[y == 1]) - mean(pb[y == 1])) - (mean(pf[y == 0]) - mean(pb[y == 0]))
}
brier <- function(p, y) mean((y - p)^2)
vif_of <- function(dat, preds) sapply(preds, function(v) {
  fml <- as.formula(paste(v, "~", paste(setdiff(preds, v), collapse = "+")))
  1 / (1 - summary(lm(fml, data = dat))$r.squared)
})

## ---- tek fit: tüm nokta tahminleri -----------------------------------------
fit0 <- fit_models(d); a0 <- auc2(fit0, d)
dl <- roc.test(roc(d$mort, fitted(fit0$base)), roc(d$mort, fitted(fit0$full)),
               method = "delong")
dcx <- d[!is.na(d$tte) & d$tte > 0, ]
cx  <- coxph(Surv(pmin(tte, 28), mort) ~ age + male + MS1 + MHCII + IIRS_resid, data = dcx)
lr  <- survdiff(Surv(pmin(tte, 28), mort) ~ I(IIRS_resid > median(IIRS_resid)), data = dcx)
lp  <- predict(fit0$full, type = "link")
cal_slope <- coef(glm(d$mort ~ lp, family = binomial))["lp"]
cal_int   <- coef(glm(d$mort ~ offset(lp), family = binomial))["(Intercept)"]

## ---- hasta düzeyi bootstrap (aynı fit fonksiyonları) ----------------------
## OOB tahmin matrisi (hasta × resample): NA = hasta o resample'da in-bag.
## Figure 6B her hastanın yalnız dışarıda bırakıldığı resample'lardaki
## tahminlerinin ortalamasını kullanır.
oob_pred_full <- matrix(NA_real_, nrow(d), B)
res <- matrix(NA_real_, B, 10, dimnames = list(NULL,
  c("auc_base","auc_full","dAUC","idi","hr","brier_base","brier_full","dBrier",
    "cal_slope","cal_int")))
for (b in seq_len(B)) {
  ib <- sample(nrow(d), nrow(d), replace = TRUE)
  db <- d[ib, ]
  fb <- try(fit_models(db), silent = TRUE); if (inherits(fb, "try-error")) next
  ab <- auc2(fb, db)
  res[b, c("auc_base","auc_full")] <- ab
  res[b, "dAUC"] <- ab["full"] - ab["base"]
  res[b, "idi"]  <- idi(fb, db)
  ## kalibrasyon ve Brier out-of-bag: in-sample kalibrasyon eğimi tanım gereği 1
  oob <- setdiff(seq_len(nrow(d)), unique(ib))
  if (length(oob) > 40 && length(unique(d$mort[oob])) == 2) {
    do   <- d[oob, ]
    po_b <- predict(fb$base, newdata = do, type = "response")
    po_f <- predict(fb$full, newdata = do, type = "response")
    oob_pred_full[oob, b] <- po_f
    res[b, "brier_base"] <- brier(po_b, do$mort)
    res[b, "brier_full"] <- brier(po_f, do$mort)
    res[b, "dBrier"]     <- res[b, "brier_full"] - res[b, "brier_base"]
    lpo <- predict(fb$full, newdata = do, type = "link")
    res[b, "cal_slope"] <- tryCatch(coef(glm(do$mort ~ lpo, family = binomial))["lpo"],
                                    error = function(e) NA)
    res[b, "cal_int"]   <- tryCatch(coef(glm(do$mort ~ offset(lpo), family = binomial))["(Intercept)"],
                                    error = function(e) NA)
  }
  dcb <- db[!is.na(db$tte) & db$tte > 0, ]
  cb  <- try(coxph(Surv(pmin(tte, 28), mort) ~ age + male + MS1 + MHCII + IIRS_resid,
                   data = dcb), silent = TRUE)
  if (!inherits(cb, "try-error")) res[b, "hr"] <- exp(coef(cb))["IIRS_resid"]
}
## Figure 6B hasta ortalamaları ile Table 6 eğim/kesisim ortalamaları aynı
## replikat kümesini kullansın: elenen replikatlar matristen de düşülür.
keep <- which(complete.cases(res))
res  <- as.data.frame(res[keep, , drop = FALSE])
oob_pred_full <- oob_pred_full[, keep, drop = FALSE]
cat("bootstrap reps:", nrow(res), "\n")
## Hasta başına OOB ortalaması (beklenen ~%37 × 2.000 resample)
oob_n    <- rowSums(!is.na(oob_pred_full))
oob_mean <- ifelse(oob_n > 0,
                   rowSums(oob_pred_full, na.rm = TRUE) / pmax(oob_n, 1), NA_real_)
cat(sprintf("OOB predictions: %d/%d patients, median %d resamples each\n",
            sum(oob_n > 0), nrow(d), as.integer(median(oob_n[oob_n > 0]))))

point <- c(auc_base = unname(a0["base"]), auc_full = unname(a0["full"]),
           dAUC = unname(a0["full"] - a0["base"]), idi = idi(fit0, d),
           hr = unname(exp(coef(cx))["IIRS_resid"]),
           ## Brier/kalibrasyon noktası: OOB tahminlerin bootstrap ortalaması
           brier_base = mean(res$brier_base), brier_full = mean(res$brier_full),
           dBrier = mean(res$dBrier), cal_slope = mean(res$cal_slope),
           cal_int = mean(res$cal_int))
q <- function(x, p) quantile(x, p, na.rm = TRUE)
boot <- data.frame(metric = names(point), point = as.numeric(point),
                   se = as.numeric(sapply(names(point), function(n) sd(res[, n], na.rm = TRUE))),
                   lo = as.numeric(sapply(names(point), function(n) q(res[, n], .025))),
                   hi = as.numeric(sapply(names(point), function(n) q(res[, n], .975))),
                   n_boot = nrow(res), row.names = NULL)
write.csv(boot, file.path(outd, "gse65682_bootstrap_ci.csv"), row.names = FALSE)

## IDI testi: eşleştirilmiş bootstrap SD'si üzerinden Z ve p (Table 8 ile aynı GA'lar)
idi_se <- boot$se[boot$metric == "idi"]
idi_z  <- point[["idi"]] / idi_se
idi_p  <- 2 * pnorm(-abs(idi_z))

## ---- Table 6 nokta tahminleri (tek fit) ------------------------------------
pt <- data.frame(
  metric = c("n_patients","n_deaths","n_cox","n_events_cox","genes_used","iirs_genes_used",
             "auc_base","auc_base_lo","auc_base_hi","auc_full","auc_full_lo",
             "auc_full_hi","dAUC","delong_p","idi","idi_se","idi_z","idi_p",
             "cox_hr","cox_hr_lo","cox_hr_hi","cox_p","logrank_p",
             "brier_full_oob","brier_base_oob","dBrier_oob","cal_slope_oob",
             "cal_int_oob","r2_residualization_all","frac_orthogonal_retained",
             "rho_raw_ms1_all","rho_resid_ms1_all","max_vif_residual_all",
             "max_vif_full_all"),
  value = c(nrow(d), sum(d$mort == 1), nrow(dcx), sum(dcx$mort == 1), length(used),
            length(intersect(IIRS, rownames(agg))),
            point[["auc_base"]], boot$lo[boot$metric == "auc_base"],
            boot$hi[boot$metric == "auc_base"],
            point[["auc_full"]], boot$lo[boot$metric == "auc_full"],
            boot$hi[boot$metric == "auc_full"],
            point[["dAUC"]], dl$p.value, point[["idi"]], idi_se, idi_z, idi_p,
            point[["hr"]], boot$lo[boot$metric == "hr"], boot$hi[boot$metric == "hr"],
            summary(cx)$coefficients["IIRS_resid", "Pr(>|z|)"], lr$pvalue,
            point[["brier_full"]], point[["brier_base"]], point[["dBrier"]],
            point[["cal_slope"]], point[["cal_int"]],
            r2_all, 1 - r2_all, rho_raw, rho_res,
            max(vif_of(sc, c("MS1","MHCII"))),
            max(vif_of(d, c("age","male","MS1","MHCII","IIRS_resid"))))
)
write.csv(pt, file.path(outd, "gse65682_table6_point_estimates.csv"), row.names = FALSE)

cat("\n--- Table 6 point estimates (single fit) ---\n")
print(format(pt, digits = 4), row.names = FALSE)
cat("\n--- bootstrap ---\n"); print(boot, digits = 4)

## ---- tanısal kontroller: VIF (predictor bazında) ve GAM --------------------
## Aynı skor tanımı üzerinden; Table 8 / Section 3.10 bu değerleri raporlar.
vif_res_pp  <- vif_of(sc, c("MS1","MHCII"))
vif_full_pp <- vif_of(d,  c("age","male","MS1","MHCII","IIRS_resid"))
gam_r <- gam_dr2 <- gam_r2 <- gam_rho <- NA_real_; gam_edf <- NA_character_
if (requireNamespace("mgcv", quietly = TRUE)) {
  g <- mgcv::gam(IIRS_raw ~ s(MS1) + s(MHCII), data = sc)
  l <- lm(IIRS_raw ~ MS1 + MHCII, data = sc)
  gam_r   <- cor(resid(g), resid(l))
  gam_dr2 <- summary(g)$r.sq - summary(l)$r.squared
  gam_r2  <- summary(g)$r.sq
  gam_rho <- cor(resid(g), sc$MS1, method = "spearman")
  gam_edf <- paste(sprintf("%.1f", summary(g)$s.table[, "edf"]), collapse = "/")
}
diag <- data.frame(
  metric = c(paste0(names(vif_res_pp), "_vif_residual_model"),
             paste0(names(vif_full_pp), "_vif_full_model"),
             "gam_r_ols_vs_spline", "gam_delta_r2", "gam_r2", "gam_resid_spearman_ms1"),
  value  = c(as.numeric(vif_res_pp), as.numeric(vif_full_pp), gam_r, gam_dr2, gam_r2, gam_rho))
write.csv(diag, file.path(outd, "gse65682_diagnostics.csv"), row.names = FALSE)
cat("\n--- diagnostics (same score definition) ---\n")
print(format(diag, digits = 4), row.names = FALSE)
cat("GAM edf:", gam_edf, "\n")

## ---- kalibrasyon onluk dilimleri -------------------------------------------
## (a) in-sample: yalnız betimleyici; kalibrasyon eğimi tanım gereği 1
## (b) out-of-bag: Figure 6B ve Table 6 aynı temelde (ayrı CSV)
d$pred <- fitted(fit0$full)
d$dec  <- cut(d$pred, quantile(d$pred, seq(0, 1, .1)), include.lowest = TRUE)
cal <- aggregate(cbind(observed = mort, expected = pred) ~ dec, data = d, FUN = mean)
cal$n <- as.numeric(table(d$dec))
write.csv(cal, file.path(outd, "gse65682_calibration_deciles.csv"), row.names = FALSE)

## OOB dilimleri: hasta öngörüsü = dışarıda bırakıldığı resample'ların ortalaması
## (in-sample dilimler OOB eğim/kesisimle karşılaştırılamaz: eğim 1'e sabitlenir)
d$pred_oob <- oob_mean
do <- d[!is.na(d$pred_oob), ]
do$dec <- cut(do$pred_oob, quantile(do$pred_oob, seq(0, 1, .1)), include.lowest = TRUE)
cal_oob <- aggregate(cbind(observed = mort, expected = pred_oob) ~ dec,
                     data = do, FUN = mean)
cal_oob$n <- as.numeric(table(do$dec))
cal_oob$mean_oob_reps <- as.numeric(tapply(oob_n[!is.na(d$pred_oob)], do$dec, mean))
write.csv(cal_oob, file.path(outd, "gse65682_calibration_deciles_oob.csv"),
          row.names = FALSE)
cat(sprintf("\ncalibration (OOB deciles): n = %d, mean predicted %.3f vs observed %.3f\n",
            nrow(do), mean(do$pred_oob), mean(do$mort)))
print(cal_oob, digits = 3)

## ---- Figure 6 ve 7: ROC ve Kaplan-Meier, AYNI fitten -----------------------
## Şekillerin içindeki tüm sayılar fit0 / dl / a0 / lr nesnelerinden gelir.
figd <- file.path(root, "ms_preview/results/figures")
dir.create(figd, showWarnings = FALSE, recursive = TRUE)
BLUE <- "#2166AC"; RED <- "#B2182B"; LWD <- 2.6

## Figure 6 — iki panel: (A) ROC, x ekseni ters 1 → 0; (B) OOB kalibrasyon dilimleri
rb <- roc(d$mort, fitted(fit0$base), quiet = TRUE, direction = "<")
rf <- roc(d$mort, fitted(fit0$full), quiet = TRUE, direction = "<")
## panel B diske yazılan OOB CSV'sinden çizilir (tek kaynak; Table 6 kalibrasyon
## satırlarıyla aynı out-of-bag temel)
calp <- read.csv(file.path(outd, "gse65682_calibration_deciles_oob.csv"),
                 stringsAsFactors = FALSE)
cal_se <- sqrt(calp$observed * (1 - calp$observed) / calp$n)
## OOB tahminler ortalamaya çekildiği için eksenleri veri aralığına sıkıştır
cal_lo <- min(c(calp$expected, calp$observed - 1.96 * cal_se))
cal_hi <- max(c(calp$expected, calp$observed + 1.96 * cal_se))
cal_pad <- (cal_hi - cal_lo) * 0.10
cal_lim <- c(max(0, cal_lo - cal_pad), min(1, cal_hi + cal_pad))

png(file.path(figd, "gse65682_roc_mortality.png"), width = 2600, height = 1300, res = 240)
par(mfrow = c(1, 2), oma = c(0, 0, 3.6, 0), mar = c(5.6, 5.4, 4.0, 1.6),
    las = 2, cex.axis = 1.05, cex.lab = 1.15)
## A) ROC
plot(1 - rb$specificities, rb$sensitivities, type = "l", col = BLUE, lwd = LWD,
     xlim = c(1, 0), ylim = c(0, 1), xlab = "Specificity", ylab = "Sensitivity",
     main = "A  Discrimination (ROC)", font.main = 2, cex.main = 1.30)
lines(1 - rf$specificities, rf$sensitivities, col = RED, lwd = LWD)
abline(a = 1, b = -1, col = "grey60", lwd = 1)
legend("bottomleft", bty = "n", cex = 0.86, seg.len = 1.3, y.intersp = 1.1,
       legend = c(sprintf("Base (AUC = %.3f)", a0[["base"]]),
                  sprintf("Full + IIRS_resid (AUC = %.3f)", a0[["full"]])),
       col = c(BLUE, RED), lwd = LWD)
## B) kalibrasyon: gözlenen vs ortalama öngörülen, 95% binom GA
plot(calp$expected, calp$observed, type = "n", xlim = cal_lim, ylim = cal_lim,
     xlab = "Mean out-of-bag predicted 28-day mortality",
     ylab = "Observed 28-day mortality",
     main = sprintf("B  Calibration by decile (OOB, n = %d)", sum(calp$n)),
     font.main = 2, cex.main = 1.30)
abline(a = 0, b = 1, col = "grey60", lwd = 1)
arrows(calp$expected, pmax(cal_lim[1], calp$observed - 1.96 * cal_se),
       calp$expected, pmin(cal_lim[2], calp$observed + 1.96 * cal_se),
       angle = 90, code = 3, length = 0.03, col = "grey40", lwd = 1.2)
lines(calp$expected, calp$observed, col = RED, lwd = 1.1, lty = 2)
points(calp$expected, calp$observed, pch = 21, bg = RED, col = "white",
       cex = 0.85 + 1.5 * sqrt(calp$n / max(calp$n)), lwd = 1.1)
mtext(sprintf("GSE65682 (n = %d): 28-day mortality prediction", nrow(d)),
      side = 3, outer = TRUE, line = 1.2, font = 2, cex = 1.15, las = 1)
dev.off()

## Figure 7 — Kaplan-Meier (medyan IIRS_resid ile iki grup)
grp <- factor(ifelse(dcx$IIRS_resid > median(dcx$IIRS_resid), "High", "Low"),
              levels = c("Low", "High"))
sf  <- survfit(Surv(pmin(tte, 28), mort) ~ grp, data = dcx)
cxg <- coxph(Surv(pmin(tte, 28), mort) ~ grp, data = dcx)
hr_raw <- exp(coef(cxg))[["grpHigh"]]
png(file.path(figd, "gse65682_kaplan_meier_survival.png"), width = 2000, height = 1800, res = 240)
par(mar = c(5.2, 5.6, 4.2, 1.6), las = 2, cex.axis = 1.05, cex.lab = 1.2)
plot(sf, col = c(BLUE, RED), lwd = LWD, mark.time = FALSE, ylim = c(0, 1),
     xlab = "Days to 28-day Follow-up", ylab = "Overall Survival Probability",
     main = "MARS Consortium (GSE65682): 28-Day Survival", font.main = 2, cex.main = 1.25)
text(5, 0.52, adj = 0, cex = 1.05, labels = sprintf(
  "Log-rank p = %.2e\nCox HR, high vs low (univariable) = %.2f (p = %.2e)",
  lr$pvalue, hr_raw, summary(cxg)$coefficients[["grpHigh", "Pr(>|z|)"]]))
legend("bottomleft", bty = "n", cex = 1.05, seg.len = 1.6,
       legend = c(sprintf("High IIRS_resid (HR = %.2f)", hr_raw), "Low IIRS_resid (Reference)"),
       col = c(RED, BLUE), lwd = LWD)
dev.off()
cat(sprintf("\nFigures written: ROC (AUC %.3f/%.3f, p=%.3f) | KM (log-rank p=%.3f, univariable HR %.2f)\n",
            a0[["base"]], a0[["full"]], dl$p.value, lr$pvalue, hr_raw))

## ---- refit479 duyarlılığı: standardizasyon + rezidü 479 içinde ------------
d479 <- d
sc479 <- score_block(d479$gsm)    # z-standardizasyon + rezidü YALNIZ 479 örnek içinde
stopifnot(identical(rownames(sc479), d479$gsm), !anyNA(sc479))
d479$IIRS_raw <- sc479$IIRS_raw; d479$MS1 <- sc479$MS1
d479$MHCII <- sc479$MHCII;     d479$IIRS_resid <- sc479$IIRS_resid
r2_479 <- summary(lm(IIRS_raw ~ MS1 + MHCII, data = sc479))$r.squared
f479  <- fit_models(d479); a479 <- auc2(f479, d479)
dl479 <- roc.test(roc(d479$mort, fitted(f479$base)), roc(d479$mort, fitted(f479$full)),
                  method = "delong")
vif_res_479  <- max(vif_of(sc479, c("MS1","MHCII")))
vif_full_479 <- max(vif_of(d479, c("age","male","MS1","MHCII","IIRS_resid")))
cx479 <- coxph(Surv(pmin(tte, 28), mort) ~ age + male + MS1 + MHCII + IIRS_resid,
               data = d479[!is.na(d479$tte) & d479$tte > 0, ])
refit <- data.frame(
  metric = c("r2_479","frac_orthogonal_retained_479","max_vif_residual_479",
             "max_vif_residual_all","max_vif_full_479","max_vif_full_all",
             "dAUC_479","delong_p_479","cox_hr_479","cox_p_479","idi_479"),
  value = c(r2_479, 1 - r2_479, vif_res_479,
            max(vif_of(sc, c("MS1","MHCII"))), vif_full_479,
            max(vif_of(d, c("age","male","MS1","MHCII","IIRS_resid"))),
            a479["full"] - a479["base"], dl479$p.value,
            exp(coef(cx479))["IIRS_resid"],
            summary(cx479)$coefficients["IIRS_resid", "Pr(>|z|)"], idi(f479, d479))
)
write.csv(refit, file.path(outd, "refit479_sensitivity.csv"), row.names = FALSE)
cat("\n--- refit479 sensitivity ---\n"); print(format(refit, digits = 4), row.names = FALSE)
