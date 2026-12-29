# =============================================================================
# make_manuscript_figures.R — AG-SEPSIS manuskripti için Figür 8 ve Figür 9
#
# Figür 8 (iirs_trajectory_transient_state.png): 3 panel
#   A Pseudotime (slingshot, harmony) haritası
#   B IIRS-hi oranı pseudotime çeyreklerinde (tepe = Q2/Q3 → geçici durum)
#   C Sürücü ifadeleri (JUN/EGR1/EPAS1/HIF1A) pseudotime decilleri —
#     terminal decilde sıçrama YOK
# Figür 9 (iirs_transient_t0_t6.png): 2 panel
#   A Hasta-içi %IIRS-hi T0→T6 eğim grafiği (5 eşli hasta)
#   B Sabit tSNE, T0 | T6, IIRS_R renkli
#
# Girdi : IIRS_DATA/trajectory/traj_pseudotime.csv, IIRS_DATA/transient/*.csv,
#         IIRS_DATA/monocytes_scored.rds (tSNE yeniden, seed=42 → aynı harita)
# Çıktı : $IIRS_MANUSCRIPT_DIR (varsayılan AG-SEPSIS/results/figures)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(cowplot)
})

DATA_DIR <- Sys.getenv("IIRS_DATA", "smoke_test/real_data")
FIG_DIR  <- Sys.getenv("IIRS_MANUSCRIPT_DIR", "/Users/abedir/Downloads/AG-SEPSIS/results/figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(42)

# --- Figür 8 panelleri -------------------------------------------------------
tr <- read.csv(file.path(DATA_DIR, "trajectory", "traj_pseudotime.csv"))
tr$hi <- tr$IIRS_R_hi

pA <- ggplot(tr, aes(harmony_1, harmony_2, colour = PT)) +
  geom_point(size = 0.15, show.legend = TRUE) +
  scale_colour_gradient(low = "#e0e0e0", high = "#b2182b") +
  theme_void() + labs(colour = "Pseudotime")

tr$PT_q <- cut(tr$PT_norm, breaks = quantile(tr$PT_norm, na.rm = TRUE),
               include.lowest = TRUE)
q_df <- aggregate(hi ~ PT_q, data = tr, FUN = mean)
pB <- ggplot(q_df, aes(PT_q, hi, fill = PT_q)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = c("#c6dbef", "#6baed6", "#2171b5", "#08306b")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Pseudotime quartile (root \u2192 tip)", y = "IIRS-hi fraction",
       title = "IIRS-hi peaks mid-trajectory") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(margin = margin(t = 12)))

dec <- cut(tr$PT_norm, breaks = seq(0, 1, 0.1), include.lowest = TRUE)
dyn <- sapply(c("JUN", "EGR1", "EPAS1", "HIF1A"), function(g)
  as.numeric(tapply(tr[[g]], dec, mean)))
dyn_df <- data.frame(decil = rep(1:10, ncol(dyn)),
                     expr = as.vector(dyn),
                     TF = rep(colnames(dyn), each = 10))
pC <- ggplot(dyn_df, aes(decil, expr, colour = TF)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Pseudotime decile (root \u2192 tip)", y = "Mean expression",
       title = "Driver TFs do not activate at the terminal decile") +
  theme_bw(base_size = 11)

fig8 <- plot_grid(pA, pB, pC, ncol = 2, labels = c("A", "B", "C"),
                  align = "hv",
                  rel_heights = c(1, 1))
ggsave(file.path(FIG_DIR, "iirs_trajectory_transient_state.png"), fig8,
       width = 13, height = 8.5, dpi = 300)

# --- Figür 9 panelleri -------------------------------------------------------
pt_sum <- read.csv(file.path(DATA_DIR, "transient", "transient_patient_timepoint.csv"))
paired <- names(which(tapply(pt_sum$timepoint, pt_sum$patient,
                             function(x) all(c("T0", "T6") %in% x))))
ps <- pt_sum[pt_sum$patient %in% paired, ]

pA9 <- ggplot(ps, aes(timepoint, pct_hi, group = patient, colour = patient)) +
  geom_line(linewidth = 1.1) + geom_point(size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "IIRS-hi occupancy exits within 6 h (all 5 patients)",
       x = NULL, y = "IIRS-hi fraction") +
  theme_bw(base_size = 11)

obj <- readRDS(file.path(DATA_DIR, "monocytes_scored.rds"))
obj <- RunTSNE(obj, reduction = "harmony", dims = 1:10, seed.use = 42,
               check_duplicates = FALSE)
eb <- Embeddings(obj, "tsne")
tdf <- data.frame(t1 = eb[, 1], t2 = eb[, 2], IIRS_R = obj$IIRS_R,
                  timepoint = obj$timepoint, patient = obj$patient)
pB9 <- ggplot(tdf[tdf$patient %in% paired, ], aes(t1, t2, colour = IIRS_R)) +
  geom_point(size = 0.1, show.legend = TRUE) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_colour_gradient2(low = "#2166ac", mid = "grey85", high = "#b2182b",
                         midpoint = 0) +
  theme_void() +
  labs(title = "Fixed tSNE map — IIRS-R, T0 vs T6") +
  theme(plot.title = element_text(margin = margin(t = 12)))

fig9 <- plot_grid(pA9, pB9, ncol = 1, labels = c("A", "B"), rel_heights = c(1, 0.85))
ggsave(file.path(FIG_DIR, "iirs_transient_t0_t6.png"), fig9,
       width = 10, height = 9, dpi = 300)

cat("Figür 8 →", file.path(FIG_DIR, "iirs_trajectory_transient_state.png"), "\n")
cat("Figür 9 →", file.path(FIG_DIR, "iirs_transient_t0_t6.png"), "\n")
