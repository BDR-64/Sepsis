# =============================================================================
# 10_donor_level_tf.R — GSE167363 donör düzeyi TF aktivitesi vs IIRS_resid
#   (keşifsel; leave-one-donor-out kararlılık ile birlikte)
# =============================================================================
# AMAÇ (hakem yanıtı): Hücre düzeyi TF sıralaması (Table 4) bağımsız hücreleri
# inferans birimi sayar; donör içi korelasyonu yok sayar. Burada TF aktiviteleri
# ve IIRS_resid DONÖR BAŞINA ortalanır (7 donör: 5 sepsis + 2 kontrol), Spearman
# ρ donörler arasında hesaplanır ve leave-one-donor-out (LODO) ile sıralamanın
# kararlılığı raporlanır. n=7 olduğu için analiz KESİFSELDIR; hiçbir TF FDR'den
# geçmez ve metinde çıkarımsal bir iddia olarak kullanılmaz (Section 3.6).
#
# Girdiler:
#   IIRS_DATA/monocytes_scored.rds       — 03'ün çıktısı (14.841 monosit)
#   IIRS_DATA/collectri_omnipath.tsv     — CollecTRI ağı (yoksa indirilir)
#
# Çıktılar (ms_preview/results/tables/):
#   gse167363_donor_level_tf.csv   — TF başına ρ, p, FDR, LODO min/max, işaret
#   gse167363_lodo_stability.csv   — LODO başına sıra Spearman'ı + top-10 korunumu
#
# Kullanım:
#   cd pipeline && Rscript 10_donor_level_tf.R
#   IIRS_DATA=/yol/real_data Rscript 10_donor_level_tf.R
#
# NOT: TF aktivitesi decoupleR::run_ulm (decoupleR >= 2.9 imzası: .source,
# .target, .mor, minsize; .times argümanı yok). Ağdaki çoklu kenarlar
# sign(mean(mor)) ile tekilleştirilir.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(decoupleR); library(dplyr); library(tidyr); library(tibble)
})

## ---- proje kökü + yollar ---------------------------------------------------
args_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- Sys.getenv("IIRS_PROJECT", if (length(args_file)) {
  normalizePath(file.path(dirname(args_file[1]), ".."))
} else normalizePath(".."))
DATA_DIR <- Sys.getenv("IIRS_DATA", file.path(root, "smoke_test/real_data"))
outd <- file.path(root, "ms_preview/results/tables")
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

## ---- dondurulmuş paneller --------------------------------------------------
GLYC   <- c("SLC2A1","SLC2A3","HK2","PFKP","ALDOA","GAPDH","PGK1","PKM","LDHA","HIF1A")
ALARM  <- c("S100A8","S100A9","S100A12","HMGB1","NAMPT","IL1B","CLEC5A")
NEGREG <- c("CD274","HAVCR2","IL10","TGFB1","SOCS3","TNFAIP3")
IIRS   <- unique(c(GLYC, ALARM, NEGREG))
MS1    <- c("RETN","ALPL","CD177","ANXA3","ARG1","IL1R2","S100A12","S100A8","S100A9",
            "MMP8","LCN2","PADI4")
MHCII  <- c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74","CIITA")

## ---- 03 çıktısı + skorlar --------------------------------------------------
o <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))
o <- AddModuleScore(o, features = list(IIRS),  name = "IIRS_raw",  nbin = 24, ctrl = 100, seed = 42)
o <- AddModuleScore(o, features = list(MS1),   name = "MS1_ams",   nbin = 24, ctrl = 100, seed = 42)
o <- AddModuleScore(o, features = list(MHCII), name = "MHCII_ams", nbin = 24, ctrl = 100, seed = 42)
o$IIRS_resid <- resid(lm(IIRS_raw1 ~ MS1_ams1 + MHCII_ams1, data = o@meta.data))
cat(sprintf("cells %d | R2 %.4f | rho resid-MS1 %.3f\n", ncol(o),
            summary(lm(IIRS_raw1 ~ MS1_ams1 + MHCII_ams1, data = o@meta.data))$r.squared,
            cor(o$IIRS_resid, o$MS1_ams1, method = "spearman")))

## ---- CollecTRI ağı (OmniPath REST; yoksa indir, varsa yeniden kullan) ------
net_file <- Sys.getenv("IIRS_COLLECTRI", file.path(DATA_DIR, "collectri_omnipath.tsv"))
if (!file.exists(net_file)) {
  url <- paste0("https://omnipathdb.org/interactions?datasets=collectri",
                "&fields=genesymbol&genesymbols=1")
  message("CollecTRI indiriliyor: ", url)
  ok <- tryCatch({ utils::download.file(url, net_file, quiet = TRUE); TRUE },
                 error = function(e) { message("indirme başarısız: ", conditionMessage(e)); FALSE })
  if (!ok || !file.exists(net_file))
    stop("CollecTRI ağı alınamadı. Ağı indirip IIRS_COLLECTRI ile yol verin:\n  ", url)
}
ct  <- read.delim(net_file, stringsAsFactors = FALSE)
net <- data.frame(source = ct$source_genesymbol, target = ct$target_genesymbol,
                  mor = ifelse(ct$is_stimulation == "True",  1,
                        ifelse(ct$is_inhibition == "True", -1, 0)))
net <- net[net$mor != 0 & net$source != "" & net$target != "", ]
net <- aggregate(mor ~ source + target, data = net, FUN = function(x) sign(mean(x)))
net <- net[net$mor != 0, ]
cat("CollecTRI edges:", nrow(net), " TFs:", length(unique(net$source)), "\n")

## ---- 1.800 hücre tabakalı alt örnek (600 / outcome tabakası), seed 42 ------
stratum <- ifelse(o$outcome == "control", "control",
                  ifelse(o$outcome == "survivor", "survivor", "fatal"))
idx <- unlist(lapply(split(seq_len(ncol(o)), stratum), function(ix) sample(ix, min(600, length(ix)))))
o_sub <- o[, sort(idx)]
cat("subsample cells:", ncol(o_sub), "\n")
mat  <- GetAssayData(o_sub, layer = "data")
acts <- as.data.frame(run_ulm(mat = mat, network = net, .source = "source",
                              .target = "target", .mor = "mor", minsize = 5))
acts_w <- acts |>
  tidyr::pivot_wider(id_cols = "condition", names_from = "source", values_from = "score") |>
  tibble::column_to_rownames("condition")
acts_w <- acts_w[colnames(o_sub), , drop = FALSE]
cat("TF activity matrix:", dim(acts_w), "\n")

## ---- donör düzeyi ortalama -------------------------------------------------
md <- o@meta.data; donor <- md$patient; sub_donor <- o_sub$patient
donor_tab <- data.frame(IIRS_resid = as.numeric(tapply(md$IIRS_resid, donor, mean)),
                        row.names = sort(unique(as.character(donor))))
act_donor <- apply(acts_w, 2, function(v) tapply(v, sub_donor, mean))
act_donor <- act_donor[rownames(donor_tab), , drop = FALSE]

tf_rho <- function(dat, donors, ad) {
  sapply(colnames(ad), function(tf)
    suppressWarnings(cor(dat[donors, "IIRS_resid"], ad[donors, tf], method = "spearman")))
}
tfs   <- colnames(act_donor)
full  <- tf_rho(donor_tab, rownames(donor_tab), act_donor)
pval  <- sapply(tfs, function(tf) suppressWarnings(
  cor.test(donor_tab[["IIRS_resid"]], act_donor[, tf], method = "spearman")$p.value))
padj  <- p.adjust(pval, method = "BH")

## ---- leave-one-donor-out ---------------------------------------------------
lodo     <- sapply(rownames(donor_tab), function(d) tf_rho(donor_tab, setdiff(rownames(donor_tab), d), act_donor))
lodo_min <- apply(lodo, 1, min, na.rm = TRUE)
lodo_max <- apply(lodo, 1, max, na.rm = TRUE)
sign_cons <- rowMeans(sign(lodo) == sign(full), na.rm = TRUE)

rank_full <- rank(-full, ties.method = "min")
rank_stab <- sapply(colnames(lodo), function(d)
  cor(rank_full, rank(-lodo[, d], ties.method = "min"), method = "spearman"))
top10 <- names(sort(-full, na.last = NA))[1:10]
top10_ret <- sapply(colnames(lodo), function(d)
  sum(names(sort(-lodo[, d], na.last = NA))[1:10] %in% top10) / 10)

out <- data.frame(TF = tfs, rho_full = as.numeric(full), p = pval, FDR = padj,
                  rho_LODO_min = lodo_min, rho_LODO_max = lodo_max,
                  frac_LODO_same_sign = sign_cons, n_donors = nrow(donor_tab))
out <- out[order(-out$rho_full), ]
write.csv(out, file.path(outd, "gse167363_donor_level_tf.csv"), row.names = FALSE)

stab <- data.frame(donor_left_out = colnames(lodo),
                   rank_spearman_vs_full = as.numeric(rank_stab),
                   top10_retained = as.numeric(top10_ret))
write.csv(stab, file.path(outd, "gse167363_lodo_stability.csv"), row.names = FALSE)

cat("\nTop 15 donor-level TFs (Spearman across 7 donors):\n")
print(head(out[, c("TF","rho_full","p","FDR","rho_LODO_min","rho_LODO_max","frac_LODO_same_sign")], 15),
      digits = 3)
cat("\nTable 4 top-8 cell-level TFs, donor-level values:\n")
print(out[out$TF %in% c("JUN","BMAL1","EPAS1","AR","EGR1","PPARD","NFKB","TEAD4"),
          c("TF","rho_full","p","rho_LODO_min","rho_LODO_max","frac_LODO_same_sign")], digits = 3)
cat("\nLODO stability:\n"); print(stab, digits = 3)
cat("\nDonor IIRS_resid:\n"); print(round(donor_tab, 3))
cat("\nCells per donor:\n"); print(table(donor))
