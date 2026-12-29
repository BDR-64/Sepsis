# =============================================================================
# 01_download_qc.R — GEO indirme, QC, çift hücre filtreleme
# IIRS 2.0 pipeline | seed: config/gene_sets.yaml
# =============================================================================
# Not: GSE167363 = Qiu et al. 2021 (5 hasta, 2 non-suv). Bu kohortta
# outcome-istatistiği YAPILMAZ (hasta=batch=outcome confound'u nedeniyle).
# =============================================================================

library(Seurat)
library(yaml)
library(GEOquery)
library(scDblFinder)
library(SingleCellExperiment)

cfg <- yaml::read_yaml("config/gene_sets.yaml")
set.seed(cfg$seed)

DATA_DIR <- Sys.getenv("IIRS_DATA", "data")
dir.create(file.path(DATA_DIR, "raw"), recursive = TRUE, showWarnings = FALSE)

# --- Dataset kayıt defteri -------------------------------------------------
# WP2-shortlist'ten ikinci kohort eklenene kadar boş bırakılır; GSE167363
# pilot olarak indirilir.
datasets <- list(
  GSE167363 = list(
    type   = "10x",
    files  = c("GSE167363_RAW.tar"),           # GEO supplementary counts
    role   = "pilot",                           # çıkarımsal DE YOK
    # Klinik metadata Qiu 2021 (JLB, PMC8629881) Table 1'den curate edildi.
    # Örnek adları: HC1/HC2, P25, S2, S3 (survivor), NSES (=P34, non-suv
    # erken, <30 gün), P50 (non-suv geç, 1 günde öldü); her hasta T0+T6.
    sample_annot = data.frame(
      sample  = c("HC1", "HC2", "P25", "S2", "S3", "NSES", "P50"),
      patient = c("HC1", "HC2", "P25", "S2", "S3", "NSES", "P50"),
      outcome = c("control", "control", "survivor", "survivor", "survivor",
                  "nonsurvivor_early", "nonsurvivor_late"),
      stringsAsFactors = FALSE)
  ),
  # Smoke test: sentetik 10x dizini (tests/make_synthetic.R üretir)
  SYNTH = list(
    type     = "10x",
    role     = "discovery",
    local_dir = file.path(DATA_DIR, "synth/10x"),  # varsa GEO yerine kullanılır
    meta_csv  = file.path(DATA_DIR, "metadata/SYNTH_clinical.csv")
  )
  # WP2 örneği:
  # GSEXXXXXX = list(type="10x", files=..., role="discovery", meta_csv=...)
)

# --- İndirme (idempotent) ---------------------------------------------------
download_geo <- function(gse) {
  rawdir <- file.path(DATA_DIR, "raw", gse)
  if (!dir.exists(rawdir)) {
    getGEOSuppFiles(gse, baseDir = file.path(DATA_DIR, "raw"), makeDirectory = TRUE)
  }
  rawdir
}

# --- 10x matrix yükleme -----------------------------------------------------
# GEO flat düzeni: GSM_XXX_<sample>_matrix.mtx.gz (örnek-bazlı, klasörsüz)
read_flat_10x <- function(prefix) {
  m <- Matrix::readMM(gzfile(paste0(prefix, "_matrix.mtx.gz")))
  feat <- read.delim(gzfile(paste0(prefix, "_features.tsv.gz")),
                     header = FALSE, sep = "\t")
  bc <- readLines(gzfile(paste0(prefix, "_barcodes.tsv.gz")))
  rownames(m) <- make.unique(
    if (ncol(feat) >= 2) as.character(feat[[2]]) else as.character(feat[[1]]))
  colnames(m) <- bc
  methods::as(m, "CsparseMatrix")
}

load_dataset <- function(gse, spec) {
  # Lokal dizin verilmişse (sentetik smoke test) GEO indirmesi atlanır
  if (!is.null(spec$local_dir) && dir.exists(spec$local_dir)) {
    rawdir <- spec$local_dir
  } else if (!is.null(spec$local_dir)) {
    stop(gse, ": local_dir verildi ama bulunamadı: ", spec$local_dir)
  } else {
    rawdir <- download_geo(gse)
    tarf <- file.path(rawdir, paste0(gse, "_RAW.tar"))
    if (file.exists(tarf)) untar(tarf, exdir = rawdir)
  }

  flat <- list.files(rawdir, pattern = "_matrix\\.mtx\\.gz$")
  if (length(flat) > 0) {
    # Düz (klasörsüz) GEO düzeni: her örnek ayrı matris, GSM prefix'li
    samples <- sort(unique(sub("_matrix\\.mtx\\.gz$", "", flat)))
    stopifnot(!is.null(spec$sample_annot))
    mats <- vector("list", length(samples)); names(mats) <- samples
    meta_rows <- vector("list", length(samples))
    for (i in seq_along(samples)) {
      s <- samples[i]
      m <- read_flat_10x(file.path(rawdir, s))
      colnames(m) <- paste0(s, "_", colnames(m))  # örnek prefix (whitelist ortak!)
      mats[[i]] <- m
      tp <- regmatches(s, regexpr("_(T[0-9]+)$", s))
      # Örnek adı: GSM<no>_<hasta>_<T0|T6> → hasta kimliği annotasyonla eşleşir
      smp <- sub("_T[0-9]+$", "", sub("^GSM[0-9]+_", "", s))
      j <- match(smp, spec$sample_annot$sample)
      if (is.na(j)) stop(gse, ": örnek anotasyonu yok: ", s,
                         " (annotasyonda: ", paste(spec$sample_annot$sample,
                                                    collapse=", "), ")")
      ann <- spec$sample_annot[j, , drop = FALSE]
      meta_rows[[i]] <- data.frame(barcode = colnames(m), patient = ann$patient,
                                   timepoint = if (length(tp)) sub("^_", "", tp) else "T0",
                                   outcome = ann$outcome, sample = s,
                                   stringsAsFactors = FALSE)
    }
    counts <- do.call(cbind, mats)
    meta   <- do.call(rbind, meta_rows)
  } else {
    mtx_dirs <- list.dirs(rawdir, recursive = FALSE)
    counts <- Read10X(data.dir = if (length(mtx_dirs) == 1) mtx_dirs else rawdir)
    if (is.list(counts)) counts <- counts[[1]]   # GEX kanalı
    meta <- read.csv(spec$meta_csv, stringsAsFactors = FALSE)
    # meta_csv şeması: `barcode,patient` — barcode'lar obje colnames'iyle eşleşmeli
    stopifnot(all(c("barcode", "patient") %in% colnames(meta)))
  }

  obj <- CreateSeuratObject(counts, project = gse, min.cells = 3,
                            min.features = cfg$qc$min_features)

  hit <- match(colnames(obj), meta$barcode)
  if (all(is.na(hit))) stop(gse, ": hiçbir barcode eşleşmedi — şemayı kontrol et")
  obj$patient <- meta$patient[hit]
  for (extra in setdiff(colnames(meta), c("barcode", "patient"))) {
    obj[[extra]] <- meta[[extra]][hit]
  }
  obj$dataset <- gse
  obj$role    <- spec$role
  obj
}

# --- QC + çift hücre --------------------------------------------------------
qc_filter <- function(obj) {
  obj[["pct_mito"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["pct_ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")

  obj <- subset(obj, subset = nFeature_RNA > cfg$qc$min_features &
                          pct_mito   < cfg$qc$max_mito_pct)

  # scDblFinder — hasta-bazlı çalıştır (çift-hücre oranı hasta-içidir)
  split_objs <- SplitObject(obj, split.by = "patient")
  split_objs <- lapply(split_objs, function(o) {
    sce <- as.SingleCellExperiment(o)
    sce <- scDblFinder(sce, verbose = FALSE)
    o$scDblFinder.class <- sce$scDblFinder.class
    o
  })
  obj <- merge(split_objs[[1]], y = split_objs[-1])
  subset(obj, subset = scDblFinder.class == "singlet")
}

# --- Ana akış ---------------------------------------------------------------
# IIRS_ONLY=SYNTH sadece o dataset'i işler (smoke test); GSE167363 indirmesini
# atlamak için kullanılır.
only <- Sys.getenv("IIRS_ONLY", "")
if (nzchar(only)) {
  keep <- strsplit(only, ",")[[1]]
  stopifnot(all(keep %in% names(datasets)))
  datasets <- datasets[keep]
}
seurat_list <- lapply(names(datasets), function(g) load_dataset(g, datasets[[g]]))
names(seurat_list) <- names(datasets)

qc_list <- lapply(seurat_list, qc_filter)

saveRDS(qc_list, file.path(DATA_DIR, "qc_seurat_list.rds"))

# --- Betimleyici QC raporu --------------------------------------------------
# (Outcome gruplaması YOK; sadece hasta/rol bazlı özet)
qc_summary <- do.call(rbind, lapply(names(qc_list), function(g) {
  o <- qc_list[[g]]
  data.frame(dataset = g,
             n_cells = ncol(o),
             n_patients = length(unique(o$patient)),
             median_umis = median(o$nCount_RNA),
             median_genes = median(o$nFeature_RNA),
             median_mito = median(o$pct_mito))
}))
print(qc_summary)
write.csv(qc_summary, file.path(DATA_DIR, "qc_summary.csv"), row.names = FALSE)

message("01 tamam. Sonraki: Rscript 02_monocyte_recluster.R")
