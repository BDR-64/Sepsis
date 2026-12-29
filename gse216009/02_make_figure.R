#!/usr/bin/env Rscript
# 02_make_figure.R — Makale §3.11 için Figure 10 (iki panel):
#   (A) kompozisyon-ağırlıklı 23-gen panel katkısı, hücre tipi bazında
#   (B) IL1R2 pozitiflik yüzdesi, hücre tipi bazında
# Girdi: results/ altındaki CSV'ler (01_panel_tests.R çıktısı) — salt-okunur.
# Çıktı: ../results/figures/gse216009_dilution_il1r2.png (yeni dosya).

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

A <- read.csv("results/pseudo_bulk_contribution.csv")
B <- read.csv("results/il1r2_by_celltype.csv")

A$pct <- 100 * A$panel_contribution / sum(A$panel_contribution)
A$group <- ifelse(grepl("neutrophil", A$celltype, ignore.case = TRUE), "Neutrophils",
           ifelse(grepl("monocyte", A$celltype, ignore.case = TRUE), "Monocytes", "Other"))
A$label <- gsub("_", " ", A$celltype)

neu_pct <- sum(A$pct[A$group == "Neutrophils"])
mono_pct <- sum(A$pct[A$group == "Monocytes"])

# panel A: katkı ≥%0.5 olan hücre tipleri (monositler dâhil zaten üst sıralarda)
Ad <- A[A$pct >= 0.5, ]
Ad <- Ad[order(Ad$pct), ]
Ad$label <- factor(Ad$label, levels = Ad$label)
pal <- c(Neutrophils = "#4C72B0", Monocytes = "#DD8452", Other = "#9E9E9E")

pA <- ggplot(Ad, aes(x = pct, y = label, fill = group)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = pal, name = NULL) +
  labs(title = "A   Whole-blood panel signal by cell type",
       subtitle = sprintf("Composition-weighted: neutrophils %.1f%%, monocytes %.1f%%",
                          neu_pct, mono_pct),
       x = "Share of composition-weighted 23-gene panel signal (%)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, color = "#333333"))

# panel B: en yüksek 12 + monositler garanti olsun
B$label <- gsub("_", " ", B$celltype)
B$group <- ifelse(grepl("neutrophil", B$celltype, ignore.case = TRUE), "Neutrophils",
           ifelse(grepl("monocyte", B$celltype, ignore.case = TRUE), "Monocytes", "Other"))
top <- head(B[order(-B$pct_IL1R2), ], 12)
force <- B[B$group == "Monocytes" & !(B$label %in% top$label), ]
Bd <- rbind(top, force)
Bd <- Bd[order(Bd$pct_IL1R2), ]
Bd$label <- factor(Bd$label, levels = Bd$label)
Bd$pct100 <- 100 * Bd$pct_IL1R2

pB <- ggplot(Bd, aes(x = pct100, y = label, fill = group)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.1f", pct100)), hjust = -0.25, size = 3.1, color = "#222222") +
  scale_fill_manual(values = pal, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = "B   IL1R2 expression by cell type",
       subtitle = "MS1 panel gene; highest in immature neutrophil programs",
       x = "Cells expressing IL1R2 (%)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 10, color = "#333333"))

fig <- pA | pB
dir.create("../results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("../results/figures/gse216009_dilution_il1r2.png", fig,
       width = 13, height = 6.5, dpi = 300, bg = "white")
cat("OK: ../results/figures/gse216009_dilution_il1r2.png\n")
cat(sprintf("A: neutrophils %.1f%%, monocytes %.1f%% (toplam hücre tipi: %d)\n",
            neu_pct, mono_pct, nrow(A)))
cat(sprintf("B: %d hücre tipi çizildi; en yüksek: %s (%.1f%%)\n",
            nrow(Bd), as.character(Bd$label[nrow(Bd)]), max(Bd$pct100)))