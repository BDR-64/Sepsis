# =============================================================================
# 02_monocyte_recluster.R — monosit subset + reclustering + artifakt kontrolü
# =============================================================================
# Amaç: (a) monositleri seç, (b) hasta=batch için Harmony, (c) overclustering
# kontrolü (clustree + kök-subsampling), (d) "yeni küme" iddialarının
# hasta-dağılımını raporla.
# =============================================================================

library(Seurat)
library(harmony)
library(clustree)
library(yaml)
library(patchwork)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")

qc_list <- readRDS(file.path(DATA_DIR, "qc_seurat_list.rds"))
obj <- merge(qc_list[[1]], y = qc_list[-1])
obj <- JoinLayers(obj)   # v5: hasta-bazlı katmanları birleştir (GetAssayData için)

dir.create(file.path(DATA_DIR, "figs"), showWarnings = FALSE, recursive = TRUE)

# --- Monosit seçimi (klasik marker'lar; transkriptomik, yüzey değil) --------
MONO_MARKERS <- c("LYZ", "CD14", "FCGR3A", "S100A8", "S100A9", "VCAN", "FCN1")
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = 2000)
obj <- ScaleData(obj, features = rownames(obj))
obj <- RunPCA(obj, npcs = 30)

# genel hücre tipleri için hızlı etiketleme
obj <- FindNeighbors(obj, dims = 1:20)
obj <- FindClusters(obj, resolution = 0.6)

# Monosit seçimi: küme-bazlı oran kuralı (basit hücre-bazlı ifade yerine)
# Bir küme monositse LYZ/CD14/FCN1 ifade eden hücre oranı yüksek olmalı.
# Not: AverageExpression yerine doğrudan matris — AverageExpression, kimlikler
# sayı ile başladığında "g" öneki ekler ("0" → "g0") ve subset(idents=)
# eşleşmez.
mono_probe <- GetAssayData(obj, assay = "RNA", layer = "data")[
  intersect(c("LYZ", "CD14", "FCN1"), rownames(obj)), , drop = FALSE]
cl <- as.character(obj$seurat_clusters)
mono_frac <- tapply(seq_len(ncol(mono_probe)), cl,
                    function(ix) mean(colSums(mono_probe[, ix, drop = FALSE] > 0) > 0))
mono_cluster <- names(which(mono_frac > 0.5))   # %50 eşiği; manuel refine edilebilir
stopifnot(length(mono_cluster) > 0)
message("Monosit kümeleri: ", paste(mono_cluster, collapse = ", "))

mono <- subset(obj, idents = mono_cluster)

# --- Re-normalizasyon + Harmony (batch = patient) ---------------------------
mono <- NormalizeData(mono)
mono <- FindVariableFeatures(mono, nfeatures = 2000)
mono <- ScaleData(mono)
mono <- RunPCA(mono, npcs = 30)
mono <- RunHarmony(mono, group.by.vars = "patient", reduction.use = "pca",
                   max_iter = 30)

mono <- FindNeighbors(mono, reduction = "harmony", dims = 1:20)
mono <- RunUMAP(mono, reduction = "harmony", dims = 1:20)

# --- Overclustering kontrolü 1: clustree ------------------------------------
resolutions <- seq(0.2, 1.6, by = 0.2)
mono <- FindClusters(mono, resolution = resolutions, algorithm = 1)
ctree <- clustree(mono, prefix = "RNA_snn_res.")
ggsave(file.path(DATA_DIR, "figs/clustree_monocytes.pdf"), ctree, width = 10, height = 8)

# Seçilen rezolüsyon (clustree'de dal-verme-durma noktası; varsayılan 0.6)
SEL_RES <- 0.6
mono$cluster <- mono[[paste0("RNA_snn_res.", SEL_RES)]][, 1]
Idents(mono) <- "cluster"

# --- Overclustering kontrolü 2: bootstrap stabilitesi -----------------------
# 10 replikada hücrelerin %80'i yeniden kümelendirilir; orijinal etiketlerle
# Adjusted Rand Index (ARI) karşılaştırılır. Düşük ARI (<0.5) = overclustering.
# Hayalet-küme testi ayrıca hasta dağılımı tablosuyla yapılır (aşağıda).
local_ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab); if (n == 0) return(NA_real_)
  idx <- function(x) sum(x * (x - 1) / 2)
  sum_comb <- idx(tab)
  ra <- idx(rowSums(tab)); cb <- idx(colSums(tab))
  exp <- ra * cb / (n * (n - 1) / 2)
  (sum_comb - exp) / (max(ra, cb) - exp)
}
boot_ari <- sapply(1:10, function(i) {
  set.seed(cfg$seed + i)
  cells <- sample(colnames(mono), floor(0.8 * ncol(mono)))
  sub <- subset(mono, cells = cells)
  sub <- FindNeighbors(sub, reduction = "harmony", dims = 1:20, verbose = FALSE)
  sub <- FindClusters(sub, resolution = SEL_RES, algorithm = 1, verbose = FALSE)
  # Sıra eşleşmesi: her iki vektör de colnames(sub) (orijinal) sırasında olmalı
  ref <- as.character(mono$cluster[colnames(sub)])
  local_ari(ref, as.character(Idents(sub)))
})
message("Bootstrap stabilitesi (mean ARI): ",
        round(mean(boot_ari, na.rm = TRUE), 3),
        "  [0.6 altı = overclustering şüphesi]")

# --- "Yeni küme" iddialarının hasta/rol dağılımı ----------------------------
# Zorunlu tablo: her küme hangi hastalarda ve hangi rollerde (pilot/discovery)
prop_table <- prop.table(table(mono$cluster, mono$patient), margin = 1)
write.csv(prop_table, file.path(DATA_DIR, "cluster_patient_distribution.csv"))

# KURAL: tek bir hastada bulunan küme "yeni durum" olarak SUNULMAZ,
# sadece supplementary'de raporlanır.
single_patient_clusters <- names(which(rowSums(prop_table > 0.05) == 1))
if (length(single_patient_clusters) > 0) {
  warning("Tek-hasta kümeleri (sunum dışı): ",
          paste(single_patient_clusters, collapse = ", "))
}

# --- Monosit alt tiplerinin klasik etiketlenmesi (bilgi amaçlı) -------------
# Classical (CD14++), Intermediate (CD14++FCGR3A+), Non-classical (FCGR3A+)
p <- FeaturePlot(mono, c("CD14", "FCGR3A", "S100A8", "RETN", "HLA-DRA"),
                 ncol = 5)
ggsave(file.path(DATA_DIR, "figs/monocyte_classic_markers.pdf"), p,
       width = 18, height = 4)

# 04'ün T/NK negatif kontrolü için tüm hücreler (normalize edilmiş) kaydedilir
saveRDS(obj, file.path(DATA_DIR, "all_cells_qc.rds"))
saveRDS(mono, file.path(DATA_DIR, "monocytes_reclustered.rds"))
message("02 tamam. Sonraki: Rscript 03_score_iirs.R")
