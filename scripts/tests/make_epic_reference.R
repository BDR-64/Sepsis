# =============================================================================
# make_epic_reference.R — EPIC deconvolution referansı üretimi
# =============================================================================
# Girdi : DATA_DIR/qc_seurat_list.rds (01 çıktısı; ham sayaçlar)
# Çıktı : DATA_DIR/epic_reference.rds — gen × hücre tipi ortalama matrisi
#         (06_bulk_validation.R'in EPIC girdisi)
# Yöntem: klasik marker setleriyle hücre-bazlı argmax etiketleme,
#         sonra normalize edilmiş ortalama ifade.
# =============================================================================

library(Seurat)
library(yaml)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
DATA_DIR <- Sys.getenv("IIRS_DATA", "data")

MARKERS <- list(
  Tcell = c("CD3D", "CD3E", "CD3G", "CD2", "IL7R", "LTB", "CCL5", "TRBC2",
            "TRAC", "CD5", "THEMIS", "SKAP1", "TCF7", "LEF1", "MAL", "CD27",
            "LCK", "ZAP70", "LAT", "ITK", "BCL11B", "CCR7"),
  NK = c("NKG7", "GNLY", "KLRD1", "PRF1", "FCGR3A", "KLRF1", "NCAM1",
         "FGFBP2", "GZMB", "GZMA", "EOMES", "KLRC1", "KLRK1", "SPON2",
         "SH2D1B", "FCER1G", "TYROBP"),
  Bcell = c("CD79A", "CD79B", "MS4A1", "CD37", "CD74", "CD19", "CD22",
            "CD72", "BANK1", "BLK", "PAX5", "IGHM", "CD40", "FCRLA",
            "TNFRSF13C"),
  Mono = c("LYZ", "CD14", "FCN1", "VCAN", "S100A12", "CTSS", "CD36", "CCR2",
           "LGALS3", "MS4A7", "MAFB", "FGR", "HCK", "CTSD", "COTL1", "AIF1",
           "IFI30", "S100A8", "S100A9"),
  # Nötrofil-öncelikli atama için spesifik marker'lar (LYZ/S100A8 ile ortak değil)
  Neutrophil = c("FCGR3B", "CXCR2", "CXCR1", "CSF3R", "CEACAM8", "FPR1",
                 "FUT4", "MMP8", "MMP9", "BPI", "CAMP", "LTF", "LCN2",
                 "G0S2", "CEBPE", "TREM1", "SLPI", "PRTN3", "ELANE", "AQP9"),
  Platelet = c("PPBP", "PF4", "NRGN", "GNG11", "ITGA2B", "GP9", "GP1BA",
               "ITGB3", "TUBB1", "RGS18", "RHOD", "SNCA", "TREML1", "THBS1",
               "PF4V1"),
  DC = c("FCER1A", "CD1C", "CLEC10A", "ITGAX", "CD1E", "LILRA4", "TCF4",
         "IL3RA", "CLEC4C", "CCR7")
)
# Nötrofil-öncelikli atama: nötrofil LYZ/S100A8 ifade eder, argmax Mono'ya
# kaçırır. ≥2 spesifik nötrofil marker'ı pozitif olan hücreler nötrofil sayılır.
NEU_SPECIFIC <- c("FCGR3B", "CXCR2", "CXCR1", "CSF3R", "CEACAM8", "FPR1")

q <- readRDS(file.path(DATA_DIR, "qc_seurat_list.rds"))
obj <- merge(q[[1]], y = q[-1])
obj <- JoinLayers(obj)
obj <- NormalizeData(obj, verbose = FALSE)

common <- Reduce(intersect, lapply(MARKERS, function(g) intersect(g, rownames(obj))))
missing <- unlist(lapply(MARKERS, function(g) setdiff(g, rownames(obj))))
if (length(missing) > 0)
  message("Eksik marker'lar (atlanıyor): ", paste(missing, collapse = ", "))

mat <- GetAssayData(obj, assay = "RNA", layer = "data")[
  unique(unlist(MARKERS, use.names = FALSE)), , drop = FALSE]
mat_all <- GetAssayData(obj, assay = "RNA", layer = "data")   # tüm genler (EPIC)
mat_all <- expm1(mat_all)   # log1p → lineer (EPIC NNLS karışım doğrusallığı)

# Aşama 1: nötrofil-öncelikli atama (≥2 spesifik marker pozitif)
neu_mat <- mat[intersect(NEU_SPECIFIC, rownames(mat)), , drop = FALSE]
neu_pos <- colSums(neu_mat > 0) >= 2

# Aşama 2: kalan hücreler argmax (marker set ortalaması)
scores <- sapply(names(MARKERS), function(t) {
  gs <- intersect(MARKERS[[t]], rownames(mat))
  Matrix::colMeans(mat[gs, , drop = FALSE])
})
assign <- colnames(scores)[max.col(scores, ties.method = "first")]
assign[neu_pos] <- "Neutrophil"

tab <- table(assign)
message("Hücre tipi dağılımı:\n", paste(capture.output(print(tab)), collapse = "\n"))
stopifnot(all(c("Mono", "Neutrophil") %in% names(tab)[tab > 50]))

# Hücre tipi ortalamaları + hücreler arası varyans (EPIC ağırlıkları)
# NOT: EPIC tüm gen ister (117 marker gen az → scaling/convergence uyarısı);
# tüm normalize genler üzerinde ortalama+varyans, sigGenes = en ayırt edici N.
ref <- sapply(names(tab), function(t) {
  Matrix::rowMeans(mat_all[, assign == t, drop = FALSE])
})
ref_var <- sapply(names(tab), function(t) {
  sub <- mat_all[, assign == t, drop = FALSE]
  Matrix::rowMeans(sub^2) - Matrix::rowMeans(sub)^2   # hücre-bazlı varyans
})
rownames(ref) <- rownames(ref_var) <- rownames(mat_all)
keep <- colSums(ref) > 0
ref <- ref[, keep, drop = FALSE]
ref_var <- ref_var[, keep, drop = FALSE]

# En ayırt edici genler: hücre tipi ortalamaları arası varyansı yüksek 500
# sigGenes: tip başına en yüksek ifadeli 40 gen (global varyans seçimi
# granülosit genlerini domine edip T/B imzalarını dışarıda bırakıyordu)

sig <- unique(unlist(lapply(seq_len(ncol(ref)), function(j) {
  names(sort(ref[, j], decreasing = TRUE))[1:40]
})))
sig <- intersect(sig, rownames(ref))

# EPIC 1.x beklenen format: list(refProfiles, refProfiles.var, sigGenes)
# Sütun adları EPIC mRNA_cell_default konvansiyonuyla eşleşmeli
# (Bcells/Monocytes/Neutrophils/NKcells/Tcells/DC/Platelets)
rename_map <- c(Bcell = "Bcells", Mono = "Monocytes", Neutrophil = "Neutrophils",
                NK = "NKcells", Tcell = "Tcells", DC = "DCs", Platelet = "Platelets")
colnames(ref) <- colnames(ref_var) <- ifelse(
  colnames(ref) %in% names(rename_map), rename_map[colnames(ref)], colnames(ref))
epic_ref <- list(refProfiles = ref, refProfiles.var = ref_var, sigGenes = sig)
saveRDS(epic_ref, file.path(DATA_DIR, "epic_reference.rds"))
message("epic_reference.rds yazıldı: ", nrow(ref), " gen × ",
        ncol(ref), " hücre tipi (", paste(colnames(ref), collapse = ", "),
        "); sigGenes: ", length(sig))
