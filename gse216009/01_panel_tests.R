#!/usr/bin/env Rscript
# 01_panel_tests.R — GSE216009 (Nat Immunol 2023 whole-blood atlas) üzerinde
# makalenin 4 "kritik bağlantısını" test eder:
#   #1 seyreltme: 23-gen panelinin hücre-tipi bazlı ifadesi + kompozisyon-ağırlıklı katkı
#   #2 IL1R2: nötrofil/monosit ayrımı + MS1 genlerinin nötrofille paylaşımı
#   #3 SRS: hasta-düzeyi panel skoru karşılaştırması (betimsel)
# Salt-okunur: ../protocols okunur, çıktılar sadece results/ altına yazılır.

suppressPackageStartupMessages({ library(Seurat); library(jsonlite); library(Matrix) })
set.seed(42)

# ---------- 1) yükle -----------------------------------------------------------
t0 <- Sys.time()
con <- gzfile("data/GSE216009_sobj.rds.gz", "rb"); obj <- readRDS(con); close(con)
cat(sprintf("[load] %.0f sn, %s hücre\n", as.numeric(difftime(Sys.time(), t0, units = "secs")),
            format(ncol(obj), big.mark = ",")))
md <- obj[[]]
writeLines(colnames(md), "results/meta_columns.txt")

# ---------- 2) kolon keşfi -----------------------------------------------------
pick <- function(cands) { h <- intersect(cands, colnames(md)); if (length(h)) h[1] else NA_character_ }
annot_col <- pick(c("celltype", "cell_type", "fine_annot", "cell_annot", "annotation", "annot", "celltype_fine"))
if (is.na(annot_col)) {  # yedek: "annot/celltype" geçen ama "broad" olmayan kategori kolonu
  cand <- grep("annot|cell.?type|cluster", colnames(md), value = TRUE, ignore.case = TRUE)
  cand <- cand[!grepl("broad", cand, ignore.case = TRUE)]
  cand <- cand[sapply(cand, function(k) is.character(md[[k]]) && length(unique(md[[k]])) > 8)]
  annot_col <- if (length(cand)) cand[1] else NA_character_
}
broad_col  <- pick(c("broad_annot", "broad_celltype", "broad_annotation"))
srs_col    <- pick(c("SRS_comparison"))
pat_col    <- pick(c("sample_id", "sample", "donor", "patient", "individual", "subject", "Sample"))
cat(sprintf("[cols] annot=%s | broad=%s | srs=%s | patient=%s\n",
            annot_col, broad_col, srs_col, pat_col))
stopifnot(!is.na(annot_col), !is.na(srs_col), !is.na(pat_col))

# RNA'sı olan hücreler (protein-özel hücreler varsa ele)
if ("nCount_RNA" %in% colnames(md)) keep <- md$nCount_RNA > 0 else keep <- rep(TRUE, nrow(md))
md <- md[keep, , drop = FALSE]; obj <- subset(obj, cells = rownames(md))
X <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"),
              error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
cat(sprintf("[cells] RNA+ hücre: %s\n", format(ncol(X), big.mark = ",")))

# ---------- 3) donmuş panel ----------------------------------------------------
frozen <- fromJSON("../protocols/frozen_gene_sets.json")
panel <- unique(frozen$composite_scores$IIRS_raw$genes)
ms1   <- frozen$gene_sets$MS1_score$genes
stopifnot(all(panel %in% rownames(X)), all(ms1 %in% rownames(X)))

ct   <- as.character(md[[annot_col]])
srs  <- as.character(md[[srs_col]])
pat  <- as.character(md[[pat_col]])
# hasta kimliği: "S091_RNA" → "S091" (RFC değilse koru)
pat_id <- sub("_(RNA|PRO)$", "", pat)

# ---------- 4) hücre-tipi × gen istatistikleri ---------------------------------
grp <- sort(unique(ct))
mfun <- function(g) sapply(grp, function(k) { i <- ct == k; if (any(i)) mean(X[g, i]) else NA_real_ })
pfun <- function(g) sapply(grp, function(k) { i <- ct == k; if (any(i)) mean(X[g, i] > 0) else NA_real_ })
allg <- unique(c(panel, "IL1R2", ms1))     # panel + IL1R2 + MS1 genleri
M <- t(sapply(allg, mfun)); P <- t(sapply(allg, pfun))
colnames(M) <- colnames(P) <- grp
Mp <- M[panel, , drop = FALSE]; Pp <- P[panel, , drop = FALSE]   # yalnızca 23-gen panel
# IL1R2 ve MS1 satırları ayrıca saklanır (aşağıda)
df <- data.frame(gene = panel, Mp, check.names = FALSE)
write.csv(df, "results/celltype_panel_mean_expr.csv", row.names = FALSE)
write.csv(data.frame(gene = panel, Pp, check.names = FALSE),
          "results/celltype_panel_pct_expr.csv", row.names = FALSE)

prop <- table(ct) / length(ct)
neu  <- grepl("neutrophil", grp, ignore.case = TRUE)
mono <- grepl("monocyte", grp, ignore.case = TRUE)
contrib <- sapply(grp, function(k) sum(Mp[, k] * prop[k]))
neutro_share <- sum(contrib[neu]) / sum(contrib)
mono_share   <- sum(contrib[mono]) / sum(contrib)
write.csv(data.frame(celltype = grp, proportion = as.numeric(prop[grp]),
                     panel_contribution = as.numeric(contrib)),
          "results/pseudo_bulk_contribution.csv", row.names = FALSE)

# gen-bazlı: nötrofil / monosit ortalaması oranı (seyreltme potansiyeli)
gene_cmp <- data.frame(
  gene = panel,
  neutrophil_mean = rowMeans(Mp[, neu, drop = FALSE]),
  monocyte_mean   = rowMeans(Mp[, mono, drop = FALSE]),
  neutrophil_pct  = rowMeans(Pp[, neu, drop = FALSE]),
  monocyte_pct    = rowMeans(Pp[, mono, drop = FALSE])
)
gene_cmp$ratio_neu_mono <- gene_cmp$neutrophil_mean / pmax(gene_cmp$monocyte_mean, 1e-9)
gene_cmp$shared_myeloid <- gene_cmp$neutrophil_pct > 0.10 & gene_cmp$monocyte_pct > 0.10
write.csv(gene_cmp, "results/gene_neutrophil_vs_monocyte.csv", row.names = FALSE)

# ---------- 5) IL1R2 + MS1 paylaşımı -------------------------------------------
il1r2 <- data.frame(
  celltype = grp,
  pct_IL1R2 = as.numeric(P["IL1R2", ]),
  mean_IL1R2 = as.numeric(M["IL1R2", ])
)
write.csv(il1r2, "results/il1r2_by_celltype.csv", row.names = FALSE)

ms1_any <- Matrix::colSums(X[ms1, , drop = FALSE] > 0) > 0   # herhangi bir MS1 geni+
ms1_fr  <- Matrix::colSums(X[ms1, , drop = FALSE] > 0)
neu_cells <- grepl("neutrophil", ct, ignore.case = TRUE)
mono_cells <- grepl("monocyte", ct, ignore.case = TRUE)
ms1_tab <- data.frame(
  compartment = c("neutrophils", "monocytes"),
  n_cells = c(sum(neu_cells), sum(mono_cells)),
  pct_any_MS1_gene = c(mean(ms1_any[neu_cells]), mean(ms1_any[mono_cells])),
  mean_MS1_genes_detected = c(mean(ms1_fr[neu_cells]), mean(ms1_fr[mono_cells])),
  pct_IL1R2_pos = c(mean(X["IL1R2", neu_cells] > 0), mean(X["IL1R2", mono_cells] > 0))
)
write.csv(ms1_tab, "results/ms1_gene_share_neutrophils.csv", row.names = FALSE)

# ---------- 6) hasta-düzeyi panel skoru (monositler) ---------------------------
mono_idx <- which(mono_cells)
Xm <- X[panel, mono_idx]
mu <- Matrix::rowMeans(Xm)
sdv <- sqrt(Matrix::rowMeans(Xm ^ 2) - mu ^ 2); sdv[sdv == 0 | is.na(sdv)] <- 1
Zm <- (Xm - mu) / sdv
score <- Matrix::colMeans(Zm)   # per-gene z-mean (makaleyle aynı kural)
p_cells <- pat_id[mono_idx]; s_cells <- srs[mono_idx]

pat_tab <- do.call(rbind, lapply(split(seq_along(p_cells), p_cells), function(ix) {
  data.frame(patient = p_cells[ix[1]],
             srs = names(sort(table(s_cells[ix]), decreasing = TRUE))[1],
             n_monocytes = length(ix),
             mono_panel_score = mean(score[ix]))
}))
# tüm hücrelerden kompozisyon + geniş SRS etiketi
pat_all <- do.call(rbind, lapply(split(seq_along(pat_id), pat_id), function(ix) {
  data.frame(patient = pat_id[ix[1]],
             srs = names(sort(table(srs[ix]), decreasing = TRUE))[1],
             diagnosis = if ("diagnosis" %in% colnames(md)) as.character(md$diagnosis[ix[1]]) else NA,
             n_cells = length(ix),
             neutrophil_frac = mean(grepl("neutrophil", ct[ix], ignore.case = TRUE)),
             monocyte_frac = mean(grepl("monocyte", ct[ix], ignore.case = TRUE)))
}))
pat_tab <- merge(pat_tab, pat_all[, c("patient", "neutrophil_frac", "monocyte_frac", "n_cells", "diagnosis")],
                 by = "patient")
write.csv(pat_tab, "results/patient_scores.csv", row.names = FALSE)

# SRS1 vs non_SRS1 (akut sepsis) — hasta bazında, betimsel
a <- pat_tab[pat_tab$srs == "SRS1", ]; b <- pat_tab[pat_tab$srs == "non_SRS1", ]
wx <- function(x, y) if (length(x) >= 3 && length(y) >= 3) wilcox.test(x, y)$p.value else NA_real_
srs_sum <- data.frame(
  metric = c("mono_panel_score", "neutrophil_frac", "monocyte_frac"),
  median_SRS1 = c(median(a$mono_panel_score), median(a$neutrophil_frac), median(a$monocyte_frac)),
  median_nonSRS1 = c(median(b$mono_panel_score), median(b$neutrophil_frac), median(b$monocyte_frac)),
  wilcoxon_p = c(wx(a$mono_panel_score, b$mono_panel_score),
                 wx(a$neutrophil_frac, b$neutrophil_frac),
                 wx(a$monocyte_frac, b$monocyte_frac)),
  n_SRS1 = nrow(a), n_nonSRS1 = nrow(b)
)
write.csv(srs_sum, "results/srs1_vs_nonSRS1_patient_level.csv", row.names = FALSE)

# ---------- 7) özet -------------------------------------------------------------
cat("\n=== ÖZET ===\n")
cat("Hastalar (SRS):", paste(names(table(pat_tab$srs)), table(pat_tab$srs), sep = "=", collapse = ", "), "\n")
cat(sprintf("Panel katkı payı: nötrofiller = %.1f%%, monositler = %.1f%% (gözlenen hücre kompozisyonuyla)\n",
            100 * neutro_share, 100 * mono_share))
cat(sprintf("Nötrofil/monosit ifade oranı >0.5 olan gen sayısı: %d/23 (paylaşılan miyeloid)\n",
            sum(gene_cmp$ratio_neu_mono > 0.5)))
cat("IL1R2 en yüksek hücre tipleri:\n")
print(head(il1r2[order(-il1r2$pct_IL1R2), ], 5), row.names = FALSE)
cat("\nMS1 geni paylaşımı:\n"); print(ms1_tab, row.names = FALSE)
cat("\nSRS1 vs non_SRS1 (hasta düzeyi):\n"); print(srs_sum, row.names = FALSE)
cat(sprintf("\n[toplam] %.0f sn\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
