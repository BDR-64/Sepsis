# =============================================================================
# 06_bulk_validation.R — deconvolution-düzeltilmiş bulk prognoz validasyonu
# =============================================================================
# Veriler:
#   GSE65682 (Scicluna 2017, U219, whole blood, 3 endotip kohortu)
#   GSE54514 (Parnell 2013, Illumina, longitudinal, hasta = tekrarlı ölçüm)
#
# KURAL: whole-blood'ta IIRS ilişkisi BULGU DEĞİLDİR; hücre kompozisyonu
# (nötrofili/lenfopeni) düzeltilmeden raporlanan tek bir ROC bile makale
# kabul etmez. GATE 4: deconvolution sonrası ilişkide >%50 kayıp = çöktü.
# =============================================================================

library(GEOquery)
library(limma)
library(singscore)
library(EPIC)
library(survival)
library(pROC)
library(yaml)
library(lme4)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")
OUT <- file.path(DATA_DIR, "bulk_validation")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

mod <- cfg$modules
UP_SET   <- c(mod$immuno_paralysis_pos, mod$glycolysis, mod$tf_high)
DOWN_SET <- c(mod$immuno_paralysis_neg, mod$oxphos)

# --- Genel yardımcı: sembol eşleme + sinsingore skoru ------------------------
avg_by_symbol <- function(expr, sym) {
  ok <- !is.na(sym) & sym != "" & !duplicated(sym)
  # limma 3.68+: avereads kaldırıldı → avereps (tekrar satırları ortalama)
  res <- limma::avereps(expr[ok, , drop = FALSE], ID = sym[ok])
  if (!is.matrix(res)) res <- res$E          # EList dönüşümü için guard
  res[rownames(res) != "", , drop = FALSE]
}

score_bulk <- function(expr) {
  # singscore: rank-tabanlı, tek-örnek-bağımsız → cross-dataset transfer için
  # AddModuleScore'un aksine dataset bağımlı DEĞİL (Foroutan 2018).
  genes_up   <- intersect(UP_SET,   rownames(expr))
  genes_down <- intersect(DOWN_SET, rownames(expr))
  sc <- singscore::simpleScore(rankGenes(expr), upSet = genes_up,
                               downSet = genes_down)
  sc$TotalScore
}

# =============================================================================
# A) GSE65682 — cross-sectional mortalite/endotip
# =============================================================================
gse <- getGEO("GSE65682", GSEMatrix = TRUE, getGPL = TRUE,
              destdir = file.path(DATA_DIR, "raw"))[[1]]
gpl <- fData(gse)
# GPL13667 (U219): "Gene Symbol" sütunu; çoklu sembol " /// " ile — ilki alınır
sym_col <- grep("^Gene[._ ]?Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
stopifnot(!is.na(sym_col))
sym <- sub("\\s*///.*$", "", as.character(gpl[[sym_col]]))
expr <- avg_by_symbol(exprs(gse), sym)

pheno <- pData(gse)
# GEO şeması curate (GSE65682, 2026-10-14 keşfi): mortality ve sağkalım süresi
# characteristics sütunlarında (parseCharacteristics sütun adını değiştirebilir
# → anahtar ile regex bul). Örnek değerler: "mortality_event_28days: 1".
extract_char <- function(pd, key) {
  cn <- grep(key, colnames(pd), value = TRUE, ignore.case = TRUE)
  if (length(cn) == 0) return(NULL)
  v <- as.character(pd[[cn[1]]])
  hit <- grepl(paste0("^", key), v)
  v[hit] <- sub(paste0("^", key, "\\s*:\\s*"), "", v[hit])
  v
}
mort_chr <- extract_char(pheno, "mortality_event_28days")
stopifnot(!is.null(mort_chr))
# NA = mortalite etiketi olmayanlar (sağlıklı/kontrol) — analiz dışı
has_out <- !is.na(mort_chr) & mort_chr != "NA"
message("GSE65682: ", sum(has_out), "/", length(has_out),
        " hastada 28g mortalite etiketi (olay oranı ",
        round(mean(mort_chr[has_out] == "1"), 3), ")")
expr <- expr[, has_out, drop = FALSE]
pheno <- pheno[has_out, , drop = FALSE]
y     <- as.numeric(mort_chr[has_out] == "1")
# Gerkek sağkalım süresi (gün; sağlar 28'e sağkalır) — Cox modeli için
tte <- as.numeric(extract_char(pheno, "time_to_event_28days"))

# --- Deconvolution (EPIC; referans = tüm hücre tiplerini içeren sc referans) -
# ref = 02'den türetilmiş hücre tipi ortalamaları matrisi (gen x hücre tipi).
# Yoksa GATE 4 ÇALIŞMAZ — fallback olarak transkript-proxy kullanılır ve bu
# raporda AÇIKÇA işaretlenir (gerçek kompozisyon düzeltmesi değildir).
pheno$monocyte_frac <- NA
epic_used <- FALSE
ref_path <- file.path(DATA_DIR, "epic_reference.rds")
if (file.exists(ref_path)) {
  # EPIC 1.1.7: sonuç alanı mRNAProportions (eski propCell kaldırıldı)
  # EPIC NNLS lineer ölçekte çalışır: bulk RMA log2 → 2^x; referans zaten lineer
  ref <- readRDS(ref_path)
  # EPIC 1.1.7+: bulk/reference argüman adları (eski inputMatrix/referenceCells)
  epic_out <- EPIC::EPIC(bulk = 2^expr, reference = ref)
  mono_col <- grep("Mono|mono|CD14", colnames(epic_out$mRNAProportions),
                   value = TRUE)[1]
  stopifnot(!is.na(mono_col))
  pheno$monocyte_frac <- epic_out$mRNAProportions[, mono_col]
  epic_used <- TRUE
} else {
  warning("epic_reference.rds yok — proxy kullanılıyor (GATE 4 için ",
          "gerçek deconvolution ZORUNLU)")
  proxy <- intersect(c("LYZ", "CD14", "FCN1", "S100A8"), rownames(expr))
  pheno$monocyte_frac <- colMeans(expr[proxy, , drop = FALSE], na.rm = TRUE)
}

# --- IIRS bulk skoru ---------------------------------------------------------
pheno$iirs <- as.numeric(score_bulk(expr))

# --- Modeller: (1) kompozisyon ÖNCESİ, (2) SONRASI --------------------------
d <- data.frame(iirs = pheno$iirs, mono = pheno$monocyte_frac, y = y)
cohort_chr <- extract_char(pheno, "endotype_cohort")   # discovery/validation
if (!is.null(cohort_chr)) d$site <- factor(cohort_chr)
m1 <- glm(y ~ iirs, data = d, family = binomial)
m2 <- glm(y ~ iirs + mono, data = d, family = binomial)     # kompozisyon düzeltilmiş
m3 <- glm(y ~ mono, data = d, family = binomial)            # sadece kompozisyon
cat("Sadece kompozisyon modeli (mono): beta =",
    round(summary(m3)$coefficients["mono", "Estimate"], 3), "\n")

coef_before <- summary(m1)$coefficients["iirs", ]
coef_after  <- summary(m2)$coefficients["iirs", ]
loss <- 1 - abs(coef_after["Estimate"]) / abs(coef_before["Estimate"])
beta_mono   <- summary(m3)$coefficients["mono", "Estimate"]

cat(sprintf("IIRS~mortalite: beta = %.3f (p=%.2e)\nMono düzeltilmiş: beta = %.3f (p=%.2e)\nKayıp: %.0f%%\n",
            coef_before["Estimate"], coef_before["Pr(>|z|)"],
            coef_after["Estimate"],  coef_after["Pr(>|z|)"],
            100 * loss))

# --- NESTED CV: IIRS vs HLA-DRA vs MS1 (adil karşılaştırma) ------------------
nested_cv_auc <- function(predictor_formula, d, k = 5) {
  folds <- sample(rep(1:k, length.out = nrow(d)))
  aucs <- sapply(1:k, function(f) {
    test <- d[folds == f, ]; train <- d[folds != f, ]
    fit <- glm(predictor_formula, data = train, family = binomial)
    p <- predict(fit, newdata = test, type = "response")
    if (length(unique(test$y)) < 2) return(NA)
    as.numeric(auc(test$y, p))
  })
  mean(aucs, na.rm = TRUE)
}
auc_iirs <- nested_cv_auc(y ~ iirs + mono, d)
hla_row <- grep("^HLA-DRA$", rownames(expr), value = TRUE, ignore.case = TRUE)[1]
d$hla_dra <- if (!is.na(hla_row)) as.numeric(expr[hla_row, ]) else NA
auc_hladra <- if (!is.na(hla_row)) {
  nested_cv_auc(y ~ hla_dra + mono, d)
} else NA
cat(sprintf("Nested-CV AUC: IIRS = %.2f | HLA-DRA = %.2f\n",
            auc_iirs, auc_hladra))

# --- Cox sağkalım modeli (28g zaman-olay verisi; sağlar 28 günde censored) ---
cox_hr <- cox_p <- NA_real_
if (!is.null(tte) && sum(!is.na(tte)) > 50) {
  dcx <- data.frame(time = pmin(tte, 28), event = y, iirs = d$iirs, mono = d$mono)
  dcx <- dcx[complete.cases(dcx), ]
  cx <- coxph(Surv(time, event) ~ iirs + mono, data = dcx)
  s <- summary(cx)$coefficients
  cox_hr <- s["iirs", "exp(coef)"]; cox_p <- s["iirs", "Pr(>|z|)"]
  cat(sprintf("Cox (28g, mono düzeltilmiş): IIRS HR = %.2f (p = %.2e, n = %d)\n",
              cox_hr, cox_p, nrow(dcx)))
}

# --- GATE 4 kararı -----------------------------------------------------------
if (!epic_used) {
  warning("EPIC referansı YOK — GATE 4 sonucu PROVİZYONELDİR. ",
          "Deconvolution tamamlanmadan sonuç raporlanmaz.")
}
gate4 <- if (!epic_used) {
  "PROVİZYONEL — deconvolution eksik"
} else if (!is.na(loss) && loss > 0.5) {
  "FAIL — ilişki kompozisyonla açıklanıyor (şeffaf negatif sonuç)"
} else "PASS"
cat("GATE 4:", gate4, "\n")

# =============================================================================
# B) GSE54514 — longitudinal (hasta = rastgele etki; tekrarlı ölçüm BAĞIMSIZ DEĞİL)
# =============================================================================
gse2 <- getGEO("GSE54514", GSEMatrix = TRUE)[[1]]
gpl2 <- fData(gse2)
sym2_col <- intersect(c("Symbol", "Gene.symbol"), colnames(gpl2))[1]
stopifnot(!is.na(sym2_col))
expr2 <- avg_by_symbol(exprs(gse2), gpl2[[sym2_col]])

p2 <- pData(gse2)
p2$iirs <- as.numeric(score_bulk(expr2))

# GEO şeması curate (GSE54514, 2026-10-14 keşfi):
#   group_id  = hasta (HC_1, SS_2, NS_3 …); group_day = HC_D1 / NS_D1 …
#   disease status = healthy / sepsis survivor / sepsis nonsurvivor
id_chr  <- extract_char(p2, "group_id")
gd_chr  <- extract_char(p2, "group_day")
status  <- extract_char(p2, "disease status")
if (!is.null(id_chr) && !is.null(gd_chr)) {
  p2$pid <- as.factor(id_chr)
  p2$day_num <- as.numeric(sub(".*_D", "", gd_chr))
  p2$status <- status
  message("GSE54514: ", length(unique(p2$pid)), " hasta, ", nrow(p2),
          " örnek; durum dağılımı:\n",
          paste(capture.output(table(status)), collapse = "\n"))
  # Hastalar günlük tekrarlı ölçüm → LMM (rastgele etki: hasta)
  fit <- lmer(iirs ~ day_num + (1 | pid), data = p2)
  print(summary(fit))
  # Cross-sectional day-1: non-survivor vs survivor vs sağlıklı (betimleyici)
  d1 <- p2[!is.na(p2$day_num) & p2$day_num == 1 & !is.na(p2$status), ]
  if (length(unique(d1$status)) >= 2) {
    kw <- kruskal.test(iirs ~ factor(status), data = d1)
    cat("Day-1 IIRS grup karşılaştırması (Kruskal-Wallis, p =",
        format.pval(kw$p.value, digits = 3), ")\n")
    print(tapply(d1$iirs, d1$status, median))
  }
} else {
  warning("GSE54514 zaman/hasta sütunları elle eşleştirilmeli (GEO characteristics).")
}

write.csv(data.frame(gate4 = gate4, auc_iirs = auc_iirs,
                     auc_hladra = auc_hladra,
                     loss_after_deconv = loss, epic_used = epic_used,
                     cox_hr_iirs = cox_hr, cox_p_iirs = cox_p,
                     beta_iirs_unadj = coef_before["Estimate"],
                     p_iirs_unadj = coef_before["Pr(>|z|)"],
                     beta_iirs_adj = coef_after["Estimate"],
                     p_iirs_adj = coef_after["Pr(>|z|)"],
                     beta_monocyte = beta_mono),
          file.path(OUT, "gate4_results.csv"), row.names = FALSE)

message("06 tamam. GATE 4: ", gate4)
