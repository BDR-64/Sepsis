# =============================================================================
# make_synthetic.R — smoke test için sentetik 10x benzeri sepsis verisi
# =============================================================================
# Kullanım (repo kökünden):
#   IIRS_DATA=smoke_test/data Rscript pipeline/tests/make_synthetic.R smoke_test/data
#
# Ürettiği yapı (seed=42):
#   - 6 hasta: 4 sepsis (SYN_P1..P4) + 2 kontrol (SYN_C1..C2)
#   - Hücre tipleri: Mono / T / NK / B / Platelet
#   - Monositlerde 3 efekt (GATE 1-2'yi anlamlı kılacak şekilde):
#       IP-high  : IP_pos ×5, IP_neg(CIITA dahil) ×0.15, tf_high ×2.5
#       meta-high: glyco ×4, oxphos ×0.25
#     IP-high ve meta-high BAĞIMSIZ örneklendirilir → iki eksen ayrışır
#     (aksi halde GATE 2 yanlış fail ederdi).
#   - Hücre-bazlı lognormal kütüphane çarpanı IIRS'ten BAĞIMSIZ (GATE 1 testi)
#   - T/NK'ta LYZ=0 ve IP_pos≈0 → 04'ün negatif kontrolü çalışır
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else "smoke_test/data"
set.seed(42)

suppressPackageStartupMessages({
  library(Matrix)
  library(yaml)
})

cfg <- yaml::read_yaml("pipeline/config/gene_sets.yaml")

# --- Gen evreni --------------------------------------------------------------
ip_pos  <- cfg$modules$immuno_paralysis_pos
ip_neg  <- cfg$modules$immuno_paralysis_neg
glyco   <- cfg$modules$glycolysis
oxphos  <- cfg$modules$oxphos
tf_high <- cfg$modules$tf_high
refs    <- unlist(cfg$reference_signatures)

marker_mono  <- c("LYZ","CD14","FCGR3A","VCAN","FCN1","S100A12","CTSS","CST3",
                  "AIF1","TYROBP","FCER1G","SPON2","IFITM3","ITGAM")
marker_lymph <- c("CD3D","CD3E","IL7R","NKG7","GNLY","MS4A1","CD79A")
marker_plt   <- c("PPBP","PF4")
mt_genes <- paste0("MT-", c("ND1","ND2","CO1","CO2","ATP6","ATP8","CYB","RNR1"))
rp_genes <- paste0("RPL", c(11,13,14,15,18,19,21,23,27,32))

genes <- sort(unique(c(ip_pos, ip_neg, glyco, oxphos, tf_high, refs,
                       unlist(cfg$artifact_checks),
                       marker_mono, marker_lymph, marker_plt, mt_genes, rp_genes)))
n_target <- 1500
n_filler <- n_target - length(genes)
stopifnot(n_filler > 0)
genes <- c(genes, sprintf("GENE%04d", seq_len(n_filler)))
stopifnot(!any(duplicated(genes)))
n_genes <- length(genes)

# --- Hücre tipi baz lambda vektörleri ----------------------------------------
base_lambda <- function() {
  lam <- setNames(rep(0.6, n_genes), genes)
  lam[mt_genes] <- 1.2
  lam[rp_genes] <- 4.0
  lam
}
mult <- function(lam, gset, m) {
  hit <- intersect(gset, names(lam))
  lam[hit] <- lam[hit] * m
  lam
}
set_lam <- function(lam, gset, v) {
  hit <- intersect(gset, names(lam))
  lam[hit] <- v
  lam
}

lam_mono <- local({
  l <- base_lambda()
  l <- set_lam(l, marker_lymph, 0.02)
  l <- mult(l, marker_mono, 10)
  l <- mult(l, ip_pos, 3)
  l <- mult(l, ip_neg, 4)      # monosit baz HLA-II yüksek (IIRS-high'da düşer)
  l <- mult(l, glyco, 3)
  l <- mult(l, oxphos, 4)
  l <- mult(l, tf_high, 2)
  l <- mult(l, marker_plt, 0.02)
  l
})
no_mono_markers <- c("LYZ","CD14","FCN1","S100A8","S100A9","VCAN","S100A12")
lam_T <- local({
  l <- base_lambda()
  l <- set_lam(l, no_mono_markers, 0)   # 04'ün negatif kontrolü için şart
  l <- set_lam(l, ip_pos, 0.1)
  l <- mult(l, c("CD3D","CD3E","IL7R"), 12)
  l <- mult(l, ip_neg, 1.5)
  l <- mult(l, setdiff(marker_mono, no_mono_markers), 0.05)
  l
})
lam_NK <- local({
  l <- base_lambda()
  l <- set_lam(l, no_mono_markers, 0)
  l <- set_lam(l, ip_pos, 0.1)
  l <- mult(l, c("NKG7","GNLY"), 12)
  l <- mult(l, ip_neg, 1.5)
  l <- mult(l, setdiff(marker_mono, no_mono_markers), 0.05)
  l
})
lam_B <- local({
  l <- base_lambda()
  l <- set_lam(l, c("LYZ","CD14","FCN1"), 0.1)
  l <- mult(l, c("MS4A1","CD79A"), 12)
  l <- mult(l, ip_neg, 3)
  l <- mult(l, ip_pos, 0.3)
  l
})
lam_plt <- local({
  l <- base_lambda()
  l <- set_lam(l, c("LYZ","CD14","FCN1"), 0)
  l <- set_lam(l, ip_pos, 0.1)
  l <- mult(l, marker_plt, 15)
  l
})
lam_base <- list(Mono = lam_mono, T = lam_T, NK = lam_NK, B = lam_B,
                 Platelet = lam_plt)

# --- Faz 1: hücre planı (tip, high bayrakları, kütüphane çarpanı) -----------
patients <- c("SYN_P1","SYN_P2","SYN_P3","SYN_P4","SYN_C1","SYN_C2")
sepsis   <- patients[1:4]
n_cells  <- setNames(ifelse(patients %in% sepsis, 1800, 1200), patients)

types <- c("Mono","T","NK","B","Platelet")
p_sepsis <- c(Mono = 0.45, T = 0.28, NK = 0.12, B = 0.10, Platelet = 0.05)
p_ctrl   <- c(Mono = 0.35, T = 0.35, NK = 0.15, B = 0.10, Platelet = 0.05)

ip_high_p  <- c(SYN_P1 = 0.55, SYN_P2 = 0.15, SYN_P3 = 0.55, SYN_P4 = 0.15,
                SYN_C1 = 0.05, SYN_C2 = 0.05)
meta_high_p <- c(SYN_P1 = 0.40, SYN_P2 = 0.40, SYN_P3 = 0.40, SYN_P4 = 0.40,
                 SYN_C1 = 0.10, SYN_C2 = 0.10)

barcodes <- character(); patients_v <- character(); types_v <- character()
ip_flag <- logical(); meta_flag <- logical(); libs <- numeric()

for (pt in patients) {
  n <- n_cells[[pt]]
  prob <- if (pt %in% sepsis) p_sepsis else p_ctrl
  ty <- sample(types, n, replace = TRUE, prob = prob)
  for (i in seq_len(n)) {
    is_mono <- ty[i] == "Mono"
    barcodes  <- c(barcodes,  sprintf("%s_%05d", pt, i))
    patients_v <- c(patients_v, pt)
    types_v   <- c(types_v,   ty[i])
    ip_flag   <- c(ip_flag,   is_mono && runif(1) < ip_high_p[[pt]])
    meta_flag <- c(meta_flag, is_mono && runif(1) < meta_high_p[[pt]])
    libs      <- c(libs,      rlnorm(1, meanlog = 0, sdlog = 0.3))  # IIRS'den bağımsız
  }
  message(pt, " planlandı (", n, " hücre)")
}
n_cells_total <- length(barcodes)

# --- Faz 2: Poisson sayaçları ------------------------------------------------
message("Sayaçlar üretiliyor...")
counts <- Matrix(0, nrow = n_genes, ncol = n_cells_total, sparse = TRUE)
for (ci in seq_len(n_cells_total)) {
  ty <- types_v[ci]
  lam <- lam_base[[ty]]
  if (ty == "Mono") {
    if (ip_flag[ci]) {
      lam <- mult(lam, ip_pos, 5)
      lam <- mult(lam, ip_neg, 0.15)    # CIITA dahil HLA-II baskılanması
      lam <- mult(lam, tf_high, 2.5)
    }
    if (meta_flag[ci]) {
      lam <- mult(lam, glyco, 4)
      lam <- mult(lam, oxphos, 0.25)
    }
  }
  lambda <- pmax(lam * libs[ci], 1e-4)
  nz <- which(rpois(n_genes, lambda) > 0)
  if (length(nz)) counts[nz, ci] <- rpois(length(nz), lambda[nz])
}

# --- 10x dizini yaz ----------------------------------------------------------
out_dir <- file.path(DATA_DIR, "synth", "10x")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DATA_DIR, "metadata"), recursive = TRUE, showWarnings = FALSE)

# Read10X .tsv.gz bekler — 10x çıktısı gibi gzip'li yaz
Matrix::writeMM(counts, file.path(out_dir, "matrix.mtx"))
write.table(data.frame(barcode = barcodes), gzfile(file.path(out_dir, "barcodes.tsv.gz")),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(gene_id = genes, symbol = genes,
                       type = "Gene Expression"),
            gzfile(file.path(out_dir, "features.tsv.gz")), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
system2("gzip", c("-f", file.path(out_dir, "matrix.mtx")))  # -> matrix.mtx.gz

write.csv(data.frame(barcode = barcodes, patient = patients_v,
                     cell_type = types_v),
          file.path(DATA_DIR, "metadata", "SYNTH_clinical.csv"),
          row.names = FALSE)

detected <- colSums(counts > 0)
message("Sentetik veri yazıldı: ", out_dir)
message("  ", n_genes, " gen x ", n_cells_total, " hücre, ",
        length(patients), " hasta")
message("  Hücre tipi dağılımı: ",
        paste(names(table(types_v)), table(types_v), sep = "=", collapse = ", "))
message("  Tespit edilen gen/hücre: medyan = ", round(median(detected)),
        " (min ", min(detected), ")")
message("  IP-high monosit: ", sum(ip_flag), " | meta-high monosit: ",
        sum(meta_flag))
