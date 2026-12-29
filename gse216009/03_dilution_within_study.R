#!/usr/bin/env Rscript
# 03_dilution_within_study.R — "Resolution mismatch" (seyreltme) iddiasının
# TEK ÇALIŞMA İÇİNDE testi (makale §3.8/§4.4 bağlamı):
#   Aynı hastalar, aynı kütüphane, aynı skorlama kuralı (donmuş 23-gen panel,
#   per-gene z-mean) ile hasta başına DÖRT skor üretilir:
#     mono    = yalnızca monositlerden pseudobulk   (hücre-tipi kısıtlı)
#     pbmc    = monosit + lenfosit (nötrofil hariç) (Grondman tasarımının analogu)
#     all     = tüm RNA+ lökositler pseudobulk      (tam kan bulk'ının analogu)
#     neu     = yalnızca nötrofiller                (seyreltmenin kaynağı kontrolü)
#   Dördü de AYNI klinik okumaya karşı değerlendirilir:
#     1) SRS1 vs non_SRS1 (akut sepsis; kötü sonlanım endotipi) — birincil
#     2) Akut sepsis (SRS1+non_SRS1) vs Sağlıklı (HV) — ikincil
#     3) SRSq (sürekli, varsa) ile Spearman — üçüncül
#   Öngörü (§4.4): monosit-sınırlı skor, tüm-hücre skor kadar en az iyi
#   ilişkilenir; tüm-hücre skor kompozisyona (nötrofil fraksiyonu) bağımlıdır.
# Salt-okunur: ../protocols ve data/ okunur; yazımlar yalnızca results/ altına.
# Çıktılar: results/dilution_patient_scores.csv, results/dilution_within_study.csv

suppressPackageStartupMessages({ library(Seurat); library(jsonlite); library(Matrix) })
set.seed(42)

t0 <- Sys.time()
dir.create("results", showWarnings = FALSE)

# ---------- 1) yükle -----------------------------------------------------------
con <- gzfile("data/GSE216009_sobj.rds.gz", "rb"); obj <- readRDS(con); close(con)
md <- obj[[]]
X <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"),
              error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
rm(obj); gc()
cat(sprintf("[load] %.0f sn\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

if ("nCount_RNA" %in% colnames(md)) keep <- md$nCount_RNA > 0 else keep <- rep(TRUE, nrow(md))
md <- md[keep, , drop = FALSE]; X <- X[, keep, drop = FALSE]
cat(sprintf("[cells] RNA+ hücre: %s\n", format(ncol(X), big.mark = ",")))

# ---------- 2) donmuş panel + kompartımanlar ----------------------------------
frozen <- fromJSON("../protocols/frozen_gene_sets.json")
panel <- unique(frozen$composite_scores$IIRS_raw$genes)
stopifnot(all(panel %in% rownames(X)))

fine  <- as.character(md$fine_annot); broad <- as.character(md$broad_annot)
is_mono <- grepl("monocyte", fine, ignore.case = TRUE) | grepl("monocyte", broad, ignore.case = TRUE)
is_neu  <- grepl("neutrophil", fine, ignore.case = TRUE) | grepl("neutrophil", broad, ignore.case = TRUE)
pat  <- sub("_(RNA|PRO)$", "", as.character(md$sample_id))
srs  <- as.character(md$SRS_comparison)
dx   <- as.character(md$diagnosis)

comps <- list(
  mono = is_mono,
  pbmc = !is_neu,             # nötrofil hariç (PBMC benzeri)
  all  = rep(TRUE, ncol(X)),  # tüm lökositler
  neu  = is_neu
)
cat(sprintf("[comps] mono=%s | pbmc=%s | all=%s | neu=%s\n",
            format(sum(is_mono), big.mark = ","), format(sum(!is_neu), big.mark = ","),
            format(ncol(X), big.mark = ","), format(sum(is_neu), big.mark = ",")))

# ---------- 3) hasta-bazlı pseudobulk + per-gene z-mean skoru ------------------
# Kompartıman başına: hasta × gen ortalama ifade → hasta üzerinden gen-bazlı z → genlerin ortalaması.
pb_matrix <- function(idx) {
  M <- as.matrix(X[panel, idx, drop = FALSE])       # 23 × hücre
  g <- pat[idx]
  s <- rowsum(t(M), group = g)                       # hasta × 23 toplam
  cnt <- table(g)
  s / as.numeric(cnt[rownames(s)])
}
zmean_score <- function(P) {
  mu <- colMeans(P); sdv <- apply(P, 2, sd)
  sdv[is.na(sdv) | sdv == 0] <- 1
  rowMeans(sweep(sweep(P, 2, mu, "-"), 2, sdv, "/"))
}
P <- lapply(comps, function(idx) pb_matrix(which(idx)))
S <- sapply(P, zmean_score)                          # hasta × 4 skor
samples <- rownames(S)

# ---------- 4) hasta tablosu ---------------------------------------------------
first <- function(v, i) v[i[1]]
pdat <- do.call(rbind, lapply(split(seq_along(pat), pat), function(ix) {
  data.frame(
    patient   = first(pat, ix),
    srs       = first(srs, ix),
    diagnosis = first(dx, ix),
    n_cells   = length(ix),
    n_mono    = sum(is_mono[ix]),
    n_neu     = sum(is_neu[ix]),
    neutrophil_frac = mean(is_neu[ix]),
    monocyte_frac   = mean(is_mono[ix]),
    stringsAsFactors = FALSE
  )
}))
pdat <- pdat[match(samples, pdat$patient), ]
stopifnot(identical(pdat$patient, samples))
# SRSq (sürekli okuma) hasta ortalaması — varsa ve hasta içinde değişmiyorsa
if ("SRSq" %in% colnames(md)) {
  srsq <- suppressWarnings(as.numeric(as.character(md$SRSq)))
  srsq_mu <- tapply(srsq, pat, function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
  pdat$SRSq <- as.numeric(srsq_mu[pdat$patient])
} else pdat$SRSq <- NA_real_
pdat <- cbind(pdat, S[match(pdat$patient, samples), , drop = FALSE])
write.csv(pdat, "results/dilution_patient_scores.csv", row.names = FALSE)

# ---------- 5) aynı okumaya karşı dört skorun karşılaştırılması ---------------
auc_of <- function(x, y) {   # x = grup1 (ör. SRS1), y = grup2
  r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}
wx <- function(x, y) if (length(x) >= 3 && length(y) >= 3) wilcox.test(x, y)$p.value else NA_real_
scorlar <- c("mono", "pbmc", "all", "neu")

# 1) birincil: akut sepsis, SRS1 vs non_SRS1 (SRS_comparison hasta-bazlı etikettir)
acute <- pdat$srs %in% c("SRS1", "non_SRS1")
a <- pdat[acute & pdat$srs == "SRS1", ]; b <- pdat[acute & pdat$srs == "non_SRS1", ]
prim <- do.call(rbind, lapply(scorlar, function(s) data.frame(
  contrast = "SRS1_vs_nonSRS1 (akut sepsis)", score = s,
  n1 = nrow(a), n2 = nrow(b),
  median_1 = median(a[[s]]), median_2 = median(b[[s]]),
  wilcoxon_p = wx(a[[s]], b[[s]]), AUC = auc_of(a[[s]], b[[s]]),
  stringsAsFactors = FALSE)))

# 2) ikincil: akut sepsis (SRS1+non_SRS1) vs sağlıklı (HV)
h1 <- pdat$srs %in% c("SRS1", "non_SRS1"); h0 <- pdat$srs == "HV"
sec <- do.call(rbind, lapply(scorlar, function(s) data.frame(
  contrast = "Sepsis_acute_vs_HV", score = s,
  n1 = sum(h1), n2 = sum(h0),
  median_1 = median(pdat[[s]][h1]), median_2 = median(pdat[[s]][h0]),
  wilcoxon_p = wx(pdat[[s]][h1], pdat[[s]][h0]),
  AUC = auc_of(pdat[[s]][h1], pdat[[s]][h0]),
  stringsAsFactors = FALSE)))

# 3) üçüncül: sürekli okuma (SRSq, yalnızca akut sepsis örneklerinde sayısal) ile Spearman
sq_ok <- acute & !is.na(pdat$SRSq)
ter <- NULL
if (sum(sq_ok) >= 10 && length(unique(pdat$SRSq[sq_ok])) > 3) {
  ter <- do.call(rbind, lapply(scorlar, function(s) data.frame(
    contrast = "Spearman_vs_SRSq (akut sepsis)", score = s,
    n1 = sum(sq_ok), n2 = NA_integer_,
    median_1 = NA_real_, median_2 = NA_real_,
    wilcoxon_p = NA_real_,
    AUC = NA_real_,
    rho = cor(pdat[[s]][sq_ok], pdat$SRSq[sq_ok], method = "spearman"),
    p_spearman = cor.test(pdat[[s]][sq_ok], pdat$SRSq[sq_ok], method = "spearman",
                          exact = FALSE)$p.value,
    stringsAsFactors = FALSE)))
}
# prim/sec lack rho columns; add them before rbind so the SRSq block can be appended
prim$rho <- NA_real_; prim$p_spearman <- NA_real_
sec$rho <- NA_real_;  sec$p_spearman <- NA_real_
tab <- rbind(prim, sec, if (!is.null(ter)) ter)
if (!("rho" %in% names(tab))) tab$rho <- NA_real_
if (!("p_spearman" %in% names(tab))) tab$p_spearman <- NA_real_
write.csv(tab, "results/dilution_within_study.csv", row.names = FALSE)

# ---------- 6) mekanizma kontrolleri ------------------------------------------
comp_cor <- sapply(scorlar, function(s)
  suppressWarnings(cor(pdat[[s]], pdat$neutrophil_frac, method = "spearman")))
cross <- cor(pdat[, scorlar], method = "spearman")
cat("\n=== MEKANIZMA ===\n")
cat("Spearman(score, nötrofil fraksiyonu):\n"); print(round(comp_cor, 3))
cat("Skorlar arası Spearman:\n"); print(round(cross, 3))

cat("\n=== BİRİNCİ KARŞILAŞTIRMA: SRS1 vs non_SRS1 (akut sepsis) ===\n")
print(prim[, c("score", "n1", "n2", "median_1", "median_2", "wilcoxon_p", "AUC")], row.names = FALSE)
cat("\n=== İKİNCİ: Sepsis akut vs Sağlıklı (HV) ===\n")
print(sec[, c("score", "median_1", "median_2", "wilcoxon_p", "AUC")], row.names = FALSE)
if (!is.null(ter)) { cat("\n=== ÜÇÜNCÜ: SRSq (sürekli) ===\n")
  print(ter[, c("score", "rho", "p_spearman")], row.names = FALSE) }

cat(sprintf("\n[toplam] %.0f sn\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))