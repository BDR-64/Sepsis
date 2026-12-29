# =============================================================================
# 11_scp548_donor_level.R — SCP548 (Reyes 2020) donör düzeyi yeniden analiz
# =============================================================================
# AMAÇ: IIRS'in MS1 + MHC-II'den bağımsızlığı (orthogonality) iddiası hücre
#   düzeyinde ve in-sample kurulmuştu: OLS artığı tanım gereği regresörlerine
#   Pearson-ortogonaldır ve çıkarım birimi hücredir (pseudoreplication). Bu
#   script aynı dondurulmuş panelleri DONÖR düzeyine taşır ve iddiayı dört
#   bağımsız sınamayla yeniden kurar:
#
#     (1) in-sample  : donör ortalamaları üzerinde R²(IIRS ~ MHC-II + MS1) ve
#                      sıra-tabanlı kısmi ρ(IIRS_resid, MS1 | MHC-II)
#     (2) LODO       : leave-one-donor-out dış örneklem R² (grup dışı transfer)
#     (3) reliability: split-half (aynı donörün hücrelerinin yarısı) — donör
#                      ortalamasının ölçüm gürültüsü; Spearman-Brown düzeltmesi
#     (4) null       : 1.000 rastgele 23-gen seti, GEN ÖRTÜŞMESİNE EŞLEŞTİRİLMİŞ
#                      (IIRS ile MS1 üç gen paylaşır: S100A8/A9/A12; her null
#                      seti MS1'den tam aynı sayıda gen taşır) + paylaşılan
#                      genler iki panelden de çıkarılarak duyarlılık sınaması
#                      (eşleşmesiz null yalnız yanlılık referansı olarak kalır)
#     (+) sepsis-only: yalnız sepsis donörlerinde (1) ve (2) tekrarı
#
# KARAR KURALLARI (donör düzeyinde orthogonality ayakta kalır ⇔ hepsi PASS).
# R² ölçütü metnin GATE 2/3 tabanıyla aynı yöndedir: 0.80 bir ÜST sınırdır
#   (R² ≤ 0.80 ⇔ MS1+MHC-II en az %20 ortogonal varyans bırakıyor):
#   LODO dış örneklem R² ≤ 0.80 | kısmi ρ < 0.40 | split-half r ≥ 0.60 |
#   eşleştirilmiş ve dışlayıcı null'ların İKİSİNDE de gözlenen LODO R²
#   rastgele-setlerin 95. persentilini aşmıyor (p ≥ 0.05) | sepsis-only yön tutarlı
#
# Skorlama: dondurulmuş paneller, per-gen z-ortalaması (hücre içi değil, gen
#   bazında z; hücre skoru = gen z'lerinin ortalaması), sonra donör ortalaması.
#   Per-gen z lineer olduğu için donör ortalaması, gen-donör ortalama ifadesinden
#   kapalı biçimde hesaplanır (aynı sonuç, 65k hücre için dense matris yok).
#
# Girdiler:
#   IIRS_SCP548_RDS   — SCP548 monosit Seurat nesnesi (data slotu dolu)
#   IIRS_DONOR_COL    — donör sütunu (varsayılan "donor")
#   IIRS_GROUP_COL    — klinik grup sütunu (varsayılan "group")
#   IIRS_SEPSIS_PATTERN — sepsis etiketi regex'i (varsayılan "sepsis|septic")
#   IIRS_SELFTEST=1   — SCP548 yoksa yerel GSE167363 nesnesiyle kod yolunu çalıştırır
#
# Çıktılar (ms_preview/results/tables/):
#   scp548_donor_level_reanalysis.csv — uzun biçim: metrik, değer, ölçüt, karar
#   scp548_donor_level_lodo_folds.csv — donör başına gözlenen/öngörülen/resid
#
# Kullanım:
#   cd pipeline && IIRS_SCP548_RDS=/yol/scp548_monocytes.rds Rscript 11_scp548_donor_level.R
#   IIRS_SELFTEST=1 Rscript 11_scp548_donor_level.R      # kod yolu smoke testi
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix)
})

## ---- proje kökü + ayarlar --------------------------------------------------
args_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- Sys.getenv("IIRS_PROJECT", if (length(args_file)) {
  normalizePath(file.path(dirname(args_file[1]), ".."))
} else normalizePath(".."))
DATA_DIR <- Sys.getenv("IIRS_DATA", file.path(root, "smoke_test/real_data"))
outd <- file.path(root, "ms_preview/results/tables")
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
set.seed(as.integer(Sys.getenv("IIRS_SEED", "42")))
B_SPLIT   <- as.integer(Sys.getenv("IIRS_SPLIT_B", "200"))
N_NULL    <- as.integer(Sys.getenv("IIRS_NULL_SETS", "1000"))
MIN_CELLS <- as.integer(Sys.getenv("IIRS_MIN_CELLS", "20"))
selftest  <- Sys.getenv("IIRS_SELFTEST", "0") == "1"

## ---- dondurulmuş paneller (protocols/frozen_gene_sets.json) -----------------
GLYC   <- c("SLC2A1","SLC2A3","HK2","PFKP","ALDOA","GAPDH","PGK1","PKM","LDHA","HIF1A")
ALARM  <- c("S100A8","S100A9","S100A12","HMGB1","NAMPT","IL1B","CLEC5A")
NEGREG <- c("CD274","HAVCR2","IL10","TGFB1","SOCS3","TNFAIP3")
IIRS   <- unique(c(GLYC, ALARM, NEGREG))
MS1    <- c("RETN","ALPL","CD177","ANXA3","ARG1","IL1R2","S100A12","S100A8","S100A9",
            "MMP8","LCN2","PADI4")
MHCII  <- c("HLA-DRA","HLA-DRB1","HLA-DRB5","HLA-DQA1","HLA-DQB1","HLA-DPA1",
            "HLA-DPB1","CD74","CIITA")

## ---- girdi nesnesi ---------------------------------------------------------
rds <- Sys.getenv("IIRS_SCP548_RDS", "")
if (!nzchar(rds) && selftest) rds <- file.path(DATA_DIR, "monocytes_scored.rds")
if (!nzchar(rds) || !file.exists(rds)) {
  stop("SCP548 monosit Seurat nesnesi bulunamadı.\n",
       "  IIRS_SCP548_RDS=/yol/scp548_monocytes.rds ile yol verin.\n",
       "  (Nesne data slotunda normalize ifade, meta.data'da donör ve klinik ",
       "grup sütunları içermelidir.)\n",
       "  Kod yolunu verisiz denemek için: IIRS_SELFTEST=1")
}
obj <- readRDS(rds)
if (!inherits(obj, "Seurat")) stop("Girdi bir Seurat nesnesi değil: ", rds)

donor_col <- Sys.getenv("IIRS_DONOR_COL", if (selftest) "patient" else "donor")
group_col <- Sys.getenv("IIRS_GROUP_COL", if (selftest) "outcome" else "group")
sepsis_re <- Sys.getenv("IIRS_SEPSIS_PATTERN",
                         if (selftest) "sepsis|septic|survivor|nonsurvivor"
                         else "sepsis|septic")

md <- obj@meta.data
if (!donor_col %in% colnames(md))
  stop("Donör sütunu meta.data'da yok: '", donor_col,
       "'. Mevcut sütunlar: ", paste(colnames(md), collapse = ", "))
donor_all <- as.character(md[[donor_col]])
if (anyNA(donor_all) || any(!nzchar(donor_all)))
  stop("Donör sütununda boş değer var: ", donor_col)

if (group_col %in% colnames(md)) {
  group_all <- as.character(md[[group_col]])
} else {
  warning("Grup sütunu yok ('", group_col, "'); tüm donörler tek kol olarak işlenecek.")
  group_all <- rep("all", length(donor_all))
}

## hücre sayısı eşiği
keep <- donor_all %in% names(which(table(donor_all) >= MIN_CELLS))
if (!any(keep)) stop("Hiçbir donörde >=", MIN_CELLS, " hücre yok.")
if (!all(keep)) {
  cat(sprintf("Dışlanan donör (<%d hücre): %s\n", MIN_CELLS,
              paste(unique(donor_all[!keep]), collapse = ", ")))
  obj <- obj[, keep]
  md <- obj@meta.data
  donor_all <- as.character(md[[donor_col]])
  group_all <- group_all[keep]
}
n_cells_tot <- ncol(obj)
cat(sprintf("nesne: %s | hücre %d | donör %d\n", basename(rds), n_cells_tot,
            length(unique(donor_all))))

## ---- ifade özetleri (gen × donör ortalama ifade) ---------------------------
X <- GetAssayData(obj, layer = "data")
if (nrow(X) == 0) stop("data slotu boş.")
lv  <- sort(unique(donor_all))
fac <- factor(donor_all, levels = lv)
n   <- ncol(X)

ind <- sparseMatrix(i = seq_len(n), j = as.integer(fac), x = 1,
                    dims = c(n, length(lv)),
                    dimnames = list(colnames(X), lv))
cnt   <- colSums(ind)                       # donör başına hücre
Msum  <- as.matrix(X %*% ind)               # gen × donör toplam ifade
M     <- sweep(Msum, 2, cnt, "/")           # gen × donör ortalama ifade
mu    <- Matrix::rowMeans(X)                # gen ortalaması (hücre düzeyi)
ss    <- Matrix::rowSums(X^2)
sdv   <- sqrt(pmax((ss - n * mu^2) / (n - 1), 0))
det_frac <- Matrix::rowSums(X > 0) / n

## gen bazında z, sonra hücre/donör ortalaması: donör skoru = ortalama z
panel <- unique(c(IIRS, MS1, MHCII))
miss  <- setdiff(panel, rownames(X))
if (length(miss)) cat("panelde eksik genler (skor dışı):", paste(miss, collapse = ", "), "\n")

comp_donor <- function(genes, Mx = M) {
  g <- intersect(genes, rownames(Mx))
  g <- g[sdv[g] > 0]
  if (!length(g)) return(rep(NA_real_, ncol(Mx)))
  out <- colMeans((Mx[g, , drop = FALSE] - mu[g]) / sdv[g])
  names(out) <- colnames(Mx)
  out
}

d <- data.frame(donor = lv,
                group = as.character(tapply(group_all, fac, function(x) names(sort(table(x), decreasing = TRUE))[1])),
                n_cells = as.integer(cnt),
                IIRS  = as.numeric(comp_donor(IIRS)),
                MHCII = as.numeric(comp_donor(MHCII)),
                MS1   = as.numeric(comp_donor(MS1)),
                stringsAsFactors = FALSE)
d$sepsis <- grepl(sepsis_re, d$group, ignore.case = TRUE)
if (!any(d$sepsis)) {
  warning("Grup etiketlerinde sepsis deseni bulunamadı ('", sepsis_re,
          "'); sepsis-only sınaması atlanacak.")
}
rownames(d) <- d$donor

cat("\ndonör tablosu:\n"); print(d, digits = 3)

## ---- istatistik yardımcıları ----------------------------------------------
r2_insample <- function(dd)
  summary(lm(IIRS ~ MHCII + MS1, data = dd))$r.squared

partial_rho <- function(dd) {         # sıra-tabanlı kısmi ρ(y, x | z)
  ry <- rank(dd$IIRS_resid); rx <- rank(dd$MS1); rz <- rank(dd$MHCII)
  cor(resid(lm(ry ~ rz)), resid(lm(rx ~ rz)))
}

lodo_fit <- function(dd) {            # her donör sırayla dışarıda
  pred <- rep(NA_real_, nrow(dd))
  for (i in seq_len(nrow(dd))) {
    fit <- lm(IIRS ~ MHCII + MS1, data = dd[-i, , drop = FALSE])
    pred[i] <- as.numeric(predict(fit, newdata = dd[i, , drop = FALSE]))
  }
  oos <- 1 - sum((dd$IIRS - pred)^2) / sum((dd$IIRS - mean(dd$IIRS))^2)
  list(pred = pred, r2 = oos)
}

lodo_r2 <- function(dd) lodo_fit(dd)$r2

verdict <- function(ok) if (is.na(ok)) "NA" else if (isTRUE(ok)) "PASS" else "FAIL"

## ---- (1) in-sample ---------------------------------------------------------
d$IIRS_resid <- resid(lm(IIRS ~ MHCII + MS1, data = d))
r2_in  <- r2_insample(d)
rho_p  <- partial_rho(d)
rho_raw <- suppressWarnings(cor(d$IIRS, d$MS1, method = "spearman"))
rho_res <- suppressWarnings(cor(d$IIRS_resid, d$MS1, method = "spearman"))

## ---- (2) LODO --------------------------------------------------------------
lo <- lodo_fit(d)
d$lodo_pred  <- lo$pred
d$lodo_resid <- d$IIRS - lo$pred
r2_lodo <- lo$r2

## ---- (3) split-half güvenilirlik -------------------------------------------
cells_by_donor <- split(seq_len(n), fac)
genes_ok <- intersect(IIRS, rownames(X)); genes_ok <- genes_ok[sdv[genes_ok] > 0]
comp_subset <- function(idx) {
  f2 <- factor(donor_all[idx], levels = lv)
  i2 <- sparseMatrix(i = seq_along(idx), j = as.integer(f2), x = 1,
                     dims = c(length(idx), length(lv)))
  ms <- as.matrix(X[genes_ok, idx, drop = FALSE] %*% i2)
  cn <- colSums(i2)
  ms <- sweep(ms, 2, pmax(cn, 1), "/")
  out <- colMeans((ms - mu[genes_ok]) / sdv[genes_ok])
  out[cn == 0] <- NA_real_
  out
}
half_r <- rep(NA_real_, B_SPLIT)
for (b in seq_len(B_SPLIT)) {
  idx <- unlist(lapply(cells_by_donor, function(ix) sample(ix, max(2, floor(length(ix) / 2)))))
  half <- comp_subset(idx)
  ok <- !is.na(half)
  if (sum(ok) >= 3) half_r[b] <- suppressWarnings(cor(d$IIRS[ok], half[ok], method = "pearson"))
}
rel_mean <- mean(half_r, na.rm = TRUE)
rel_sb   <- 2 * rel_mean / (1 + rel_mean)          # Spearman-Brown
rel_q    <- quantile(half_r, c(0.025, 0.975), na.rm = TRUE)

## ---- (4) null sınamaları ---------------------------------------------------
## IIRS ile MS1 üç gen paylaşır (S100A8/A9/A12). Eşleşmesiz null hiç MS1 geni
## taşımadığı için IIRS'i yapısal olarak "MS1-benzeri" gösterir; BİRİNCİL null
## gen örtüşmesine eşleştirilir, ikinci sınama (duyarlılık) paylaşılan genleri
## iki panelden de çıkarır. Eşleşmesiz null yalnız yanlılık referansı olarak
## raporlanır.
## NOT: ortak-gen-dışı varyant panelleri küçültür (IIRS 23→20, MS1 12→9 gen),
## dolayısıyla LODO R²'deki düşüşün bir kısmı mekaniktir; iki varyantın R²'leri
## doğrudan karşılaştırılmaz, her değer kendi null dağılımına karşı okunur.
shared <- intersect(IIRS, MS1)
cat("IIRS ∩ MS1 ortak genler:", paste(shared, collapse = ", "), "\n")

bg <- names(which(det_frac > 0.05))
bg <- setdiff(bg, panel)
bg <- bg[sdv[bg] > 0]
cat("rastgele-set havuzu:", length(bg), "gen\n")
if (length(bg) < length(IIRS)) stop("Rastgele-set havuzu panelden küçük.")

ms1_ok <- intersect(MS1, rownames(M)); ms1_ok <- ms1_ok[sdv[ms1_ok] > 0]
k_shared <- min(length(shared), length(ms1_ok))

null_lodo <- function(genes) {            # aynı LODO makinesi, yeni IIRS skoru
  dd <- d
  dd$IIRS <- as.numeric(comp_donor(genes))
  dd$IIRS_resid <- resid(lm(IIRS ~ MHCII + MS1, data = dd))
  lodo_r2(dd)
}

## (4a) eşleşmesiz null (yanlılık referansı)
null_raw_r2 <- vapply(seq_len(N_NULL), function(i)
  null_lodo(sample(bg, length(IIRS))), numeric(1))
p_raw   <- (1 + sum(null_raw_r2 >= r2_lodo)) / (N_NULL + 1)
q95_raw <- as.numeric(quantile(null_raw_r2, 0.95))

## (4b) gen örtüşmesine eşleştirilmiş null (BİRİNCİL)
null_mat_r2 <- vapply(seq_len(N_NULL), function(i)
  null_lodo(c(sample(ms1_ok, k_shared), sample(bg, length(IIRS) - k_shared))),
  numeric(1))
p_mat   <- (1 + sum(null_mat_r2 >= r2_lodo)) / (N_NULL + 1)
q95_mat <- as.numeric(quantile(null_mat_r2, 0.95))

## (4c) paylaşılan genler dışlanmış duyarlılık sınaması
IIRS_x <- setdiff(IIRS, MS1)
MS1_x  <- setdiff(MS1, IIRS)
d$xIIRS <- as.numeric(comp_donor(IIRS_x))
d$xMS1  <- as.numeric(comp_donor(MS1_x))

lodo_x <- function(dd) {                  # LODO, xIIRS ~ MHCII + xMS1
  pred <- rep(NA_real_, nrow(dd))
  for (i in seq_len(nrow(dd))) {
    fit <- lm(xIIRS ~ MHCII + xMS1, data = dd[-i, , drop = FALSE])
    pred[i] <- as.numeric(predict(fit, newdata = dd[i, , drop = FALSE]))
  }
  1 - sum((dd$xIIRS - pred)^2) / sum((dd$xIIRS - mean(dd$xIIRS))^2)
}
r2_lodo_x <- lodo_x(d)
null_x_r2 <- vapply(seq_len(N_NULL), function(i) {
  dd <- d
  dd$xIIRS <- as.numeric(comp_donor(sample(bg, length(IIRS_x))))
  lodo_x(dd)
}, numeric(1))
p_x   <- (1 + sum(null_x_r2 >= r2_lodo_x)) / (N_NULL + 1)
q95_x <- as.numeric(quantile(null_x_r2, 0.95))

## ---- (+) sepsis-only -------------------------------------------------------
dsep <- d[d$sepsis, , drop = FALSE]
r2_in_sep   <- if (nrow(dsep) >= 4) r2_insample(dsep) else NA_real_
rho_p_sep   <- if (nrow(dsep) >= 5) partial_rho(transform(
                 dsep, IIRS_resid = resid(lm(IIRS ~ MHCII + MS1, data = dsep)))) else NA_real_
r2_lodo_sep <- if (nrow(dsep) >= 5) lodo_r2(dsep) else NA_real_
sep_consistent <- if (is.na(r2_lodo_sep)) NA else
  (r2_lodo_sep <= 0.80) == (r2_lodo <= 0.80) &&
  (is.na(rho_p_sep) || (rho_p_sep < 0.40) == (rho_p < 0.40))

## ---- kararlar --------------------------------------------------------------
crit <- c(
  lodo_oos_r2     = r2_lodo <= 0.80,      # üst sınır: ≥%20 ortogonal varyans
  donor_partial   = rho_p < 0.40,
  reliability     = rel_mean >= 0.60,
  null_specificity = p_mat >= 0.05 && p_x >= 0.05,  # iki null'da da MS1-benzeri DEĞİL
  sepsis_consistency = isTRUE(sep_consistent)
)
overall <- isTRUE(all(crit))

null_verdict <- verdict(crit["null_specificity"])

out <- data.frame(
  cohort = "SCP548",
  analysis = c(rep("in_sample", 4), "lodo", rep("reliability", 3),
               rep("null_raw", 3), rep("null_matched", 3),
               rep("null_excl", 4), rep("sepsis_only", 3)),
  metric = c("R2(IIRS ~ MHCII + MS1)", "rho_raw(IIRS, MS1)",
             "rho(IIRS_resid, MS1)", "partial rho(IIRS_resid, MS1 | MHCII)",
             "LODO out-of-sample R2",
             "split-half r (mean)", "split-half Spearman-Brown",
             "split-half r 2.5th pct",
             "null mean LODO R2", "null 95th pct LODO R2",
             "empirical p (null >= observed)",
             "null mean LODO R2 (overlap-matched)",
             "null 95th pct (overlap-matched)",
             "empirical p (overlap-matched)",
             "LODO out-of-sample R2 (shared genes excluded)",
             "null mean LODO R2 (shared genes excluded)",
             "null 95th pct (shared genes excluded)",
             "empirical p (shared genes excluded)",
             "R2(IIRS ~ MHCII + MS1)", "partial rho(IIRS_resid, MS1 | MHCII)",
             "LODO out-of-sample R2"),
  value = c(r2_in, rho_raw, rho_res, rho_p, r2_lodo,
            rel_mean, rel_sb, as.numeric(rel_q[1]),
            mean(null_raw_r2), q95_raw, p_raw,
            mean(null_mat_r2), q95_mat, p_mat,
            r2_lodo_x, mean(null_x_r2), q95_x, p_x,
            r2_in_sep, rho_p_sep, r2_lodo_sep),
  criterion = c("", "", "", "< 0.40", "<= 0.80",
                ">= 0.60", "", "",
                "", "", "",
                "", "", ">= 0.05",
                "<= 0.80", "", "", ">= 0.05",
                "", "< 0.40", "<= 0.80"),
  verdict = c("", "", "", verdict(crit["donor_partial"]), verdict(crit["lodo_oos_r2"]),
              verdict(crit["reliability"]), "", "",
              "", "", "",
              "", "", null_verdict,
              verdict(r2_lodo_x <= 0.80), "", "", verdict(p_x >= 0.05),
              "", verdict(!is.na(rho_p_sep) && rho_p_sep < 0.40),
              verdict(crit["sepsis_consistency"])),
  note = c(sprintf("n=%d donör; %d hücre", nrow(d), n_cells_tot),
           "", "OLS artığı; Pearson ortogonallik tanım gereği",
           "sıra-tabanlı kısmi korelasyon",
           "her donör dışarıda; R2 <= 0.80 => >=%20 ortogonal (GATE 2/3 tabanı)",
           sprintf("%d tekrar, hücrelerin yarısı", B_SPLIT),
           "2r/(1+r)", "",
           sprintf("%d rastgele %d-gen seti; panel genleri havuz dışı", N_NULL, length(IIRS)),
           "", "eşleşmesiz referans; IIRS'in S100 genleri paylaşılmıyor => yanlı",
           sprintf("her set MS1'den aynı %d geni paylaşır", k_shared), "",
           "BİRİNCİL sınama (gen örtüşmesine eşleştirilmiş)",
           sprintf("%d gen (IIRS ve MS1'den) çıkarıldı: %s; paneller IIRS %d→%d, MS1 %d→%d gen — düşüşün bir kısmı mekanik; her değer kendi null'ına karşı okunur",
                   length(shared), paste(shared, collapse = "/"),
                   length(IIRS), length(IIRS_x), length(MS1), length(MS1_x)),
           sprintf("%d rastgele %d-gen seti", N_NULL, length(IIRS_x)), "",
           "duyarlılık sınaması; birincil değil",
           sprintf("n=%d sepsis donörü", nrow(dsep)), "", ""),
  stringsAsFactors = FALSE
)

prefix <- if (selftest) "selftest_gse167363_" else "scp548_"
write.csv(out, file.path(outd, paste0(prefix, "donor_level_reanalysis.csv")), row.names = FALSE)
write.csv(d[, c("donor","group","sepsis","n_cells","IIRS","MHCII","MS1",
                "IIRS_resid","lodo_pred","lodo_resid")],
          file.path(outd, paste0(prefix, "donor_level_lodo_folds.csv")), row.names = FALSE)

## ---- konsol özeti ----------------------------------------------------------
cat("\n=== SCP548 donör düzeyi yeniden analiz ===\n")
cat(sprintf("in-sample R2           : %.4f\n", r2_in))
cat(sprintf("LODO OOS R2            : %.4f   (ölçüt <= 0.80)\n", r2_lodo))
cat(sprintf("kısmi rho (donör)      : %.4f   (ölçüt < 0.40)\n", rho_p))
cat(sprintf("split-half r / SB      : %.4f / %.4f   (ölçüt >= 0.60)\n", rel_mean, rel_sb))
cat(sprintf("null (eşleşmesiz)     : ort. %.4f, 95. pct %.4f, p %.4f   (referans)\n",
            mean(null_raw_r2), q95_raw, p_raw))
cat(sprintf("null (örtüşme eşli)    : ort. %.4f, 95. pct %.4f, p %.4f   (ölçüt p >= 0.05)\n",
            mean(null_mat_r2), q95_mat, p_mat))
cat(sprintf("null (ortak gen dışı)  : ort. %.4f, 95. pct %.4f, p %.4f   (ölçüt p >= 0.05)\n",
            mean(null_x_r2), q95_x, p_x))
cat(sprintf("ortak genler (IIRS∩MS1): %s\n", paste(shared, collapse = ", ")))
cat(sprintf("LODO R2 ortak genler dışında: %.4f   (ölçüt <= 0.80)\n", r2_lodo_x))
cat(sprintf("sepsis-only: R2 %.4f | kısmi rho %.4f | LODO R2 %.4f\n",
            r2_in_sep, rho_p_sep, r2_lodo_sep))
cat("\nkararlar:\n"); print(crit)
cat("\nGENEL: ", if (overall)
  "donör düzeyinde orthogonality AYAKTA KALIR" else
  "donör düzeyinde orthogonality AYAKTA KALMAZ", "\n", sep = "")
cat("\nYazıldı: ", file.path(outd, paste0(prefix, "donor_level_reanalysis.csv")), "\n", sep = "")
cat("Yazıldı: ", file.path(outd, paste0(prefix, "donor_level_lodo_folds.csv")), "\n", sep = "")
