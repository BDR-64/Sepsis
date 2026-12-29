#!/usr/bin/env Rscript
# 00_scp548_object.R — seyrek SCP548 matrisinden Seurat nesnesi kurar.
#
# 00_scp548_ingest.py'nin çıktısını (matrix.mtx, genes.tsv, cells.tsv) okur,
# hücre meta verisini `reyes_monocytes_scored.csv` içinden ekler ve
# 11_scp548_donor_level.R'nin beklediği nesneyi yazar:
#
#   data katmanı : log-normalize ifade (yeniden normalizasyon yapılmaz)
#   meta.data    : donor  = donor_id  (65 donör; 29 sepsis + 36 kontrol)
#                  group  = Cohort    (Bac-SEP, ICU-SEP, ICU-NoSEP, URO,
#                                      Int-URO, Leuk-UTI, Control)
#
# Kullanım:
#   Rscript pipeline/00_scp548_object.R /tmp/scp548_sparse /tmp/scp548_monocytes.rds

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("kullanım: Rscript 00_scp548_object.R <sparse_dir> [çıktı.rds]")
sparse_dir <- args[1]
out <- if (length(args) >= 2) args[2] else "scp548_monocytes.rds"
cells_csv <- Sys.getenv("IIRS_SCP548_CELLS", file.path(
  path.expand("~/Downloads/AG-SEPSIS"), "data/discovery_scRNA/reyes_monocytes_scored.csv"))

suppressPackageStartupMessages({ library(Matrix); library(Seurat) })

X <- readMM(file.path(sparse_dir, "matrix.mtx"))   # hücre x gen (yazım sırası)
X <- as(t(X), "CsparseMatrix")                      # gen x hücre
genes_raw <- readLines(file.path(sparse_dir, "genes.tsv"))
cells <- readLines(file.path(sparse_dir, "cells.tsv"))

# Seurat 5 gen adlarında '_' kabul etmez: kendisi dash'e çevirir, çakışan adları
# bozar ve counts/data katmanları arasında satır sayısı tutarsızlığı doğar
# (gerçek veride 6 gen). Adları tek noktadan sanitize edip eşlemeyi yazıyoruz.
genes <- make.unique(gsub("_", "-", genes_raw))
changed <- which(genes != genes_raw)
write.csv(data.frame(original = genes_raw[changed], stored = genes[changed]),
          file.path(sparse_dir, "gene_name_map.csv"), row.names = FALSE)
cat(sprintf("gen adları: %d | sanitize edilen: %d | eşleme: gene_name_map.csv\n",
            length(genes), length(changed)))
rownames(X) <- genes
colnames(X) <- cells

md <- read.csv(cells_csv, stringsAsFactors = FALSE)
m <- match(colnames(X), md$cell_id)
if (anyNA(m)) stop(sum(is.na(m)), " hücre meta veride bulunamadı")

obj <- CreateSeuratObject(counts = X, min.cells = 0, min.features = 0)
LayerData(obj, layer = "data") <- X
# katmanlar hizalı mı: aksi hâlde sessiz gen kaybı olur
stopifnot(identical(dim(LayerData(obj, layer = "counts")), dim(X)),
          identical(dim(LayerData(obj, layer = "data")), dim(X)),
          identical(rownames(LayerData(obj, layer = "data")), genes))
obj$donor <- md$donor_id[m]
obj$group <- md$Cohort[m]
obj$cell_state <- md$Cell_State[m]
obj$donor_clean <- md$donor_clean[m]
obj$sepsis <- obj$group %in% c("Bac-SEP", "ICU-SEP", "URO", "Int-URO")

cat(sprintf("nesne: %d gen x %d hücre | donör %d | grup: %s\n",
            nrow(obj), ncol(obj), length(unique(obj$donor)),
            paste(sort(unique(obj$group)), collapse = ", ")))
cat(sprintf("sepsis donörü %d | kontrol/non-septik donör %d\n",
            length(unique(obj$donor[obj$sepsis])),
            length(unique(obj$donor[!obj$sepsis]))))
saveRDS(obj, out)
cat("yazıldı:", out, "\n")
