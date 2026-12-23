#!/usr/bin/env Rscript
# Genera per matched 16S/shotgun sample pair (shared, 16S-only, shotgun-only)
# across shotgun min_cov cutoffs.
# Needs: Rscript scripts/build_16s_shotgun_comparison.R
suppressPackageStartupMessages({library(ggplot2); library(ggbeeswarm)})

d <- file.path("data_packet", "16S_vs_shotgun")
o <- "plots"
cat_cols <- c(Shared = "#009E73", "16S-only" = "#0072B2", "Shotgun-only" = "#D55E00")

x <- read.csv(file.path(d, "genus_pair_detection_counts_by_coverage.csv"))
x$plot_count <- x$count + 1
x$category <- factor(x$category, levels = names(cat_cols))
# Genus Jaccard-optimal shotgun cutoff (scripts/build_16s_overlap_xlsx.R). It is
# included in the input data as its own cutoff, so the panel shows actual
# boxplots at the optimum rather than an interpolated annotation line.
ov <- readxl::read_excel(file.path("plots", "16S_shotgun_overlap_summary.xlsx"), sheet = "Overall cutoffs")
opt <- unique(ov$shotgun_coverage_cutoff[ov$label == "Optimal cutoff genus" & ov$rank == "genus"])
lv <- sort(unique(x$cutoff))
stopifnot(length(opt) == 1, min(abs(lv - opt)) < 1e-10)
cut_labels <- vapply(lv, format, "", scientific = FALSE, drop0trailing = TRUE)
x$cut <- factor(x$cutoff, levels = lv, labels = cut_labels)
p <- ggplot(x, aes(cut, plot_count, color = category, fill = category)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = .75), alpha = .08) +
  geom_quasirandom(dodge.width = .75, width = .18, size = 1.7, alpha = .65) +
  stat_summary(fun = median, geom = "crossbar", width = .55, position = position_dodge(width = .75),
               color = "black", fatten = .8) +
  scale_color_manual(values = cat_cols) +
  scale_fill_manual(values = cat_cols) +
  scale_y_log10() +
  labs(x = "Shotgun min_cov cutoff (strict >)", y = "Detected genera + 1 per matched sample pair",
       color = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top", axis.text.x = element_text(angle = 45, hjust = 1))
for (ext in c("png", "pdf"))
  ggsave(file.path(o, paste0("genus_pair_boxplots_by_coverage_log.", ext)), p,
         width = 7, height = 5.5, dpi = 220)

# Small version for the Figure 2 layout.
p_small <- ggplot(x, aes(cut, plot_count, color = category, fill = category)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = .75), alpha = .08,
               linewidth = .25) +
  geom_quasirandom(dodge.width = .75, width = .18, size = .35, alpha = .6) +
  scale_color_manual(values = cat_cols) +
  scale_fill_manual(values = cat_cols) +
  scale_y_log10() +
  labs(x = "Shotgun min_cov cutoff", y = "Genera + 1 per sample pair", color = NULL, fill = NULL) +
  theme_classic(base_size = 6) +
  # Category colours are explained by the shared Figure 2 legend strip.
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 40, hjust = 1), plot.margin = margin(4, 3, 2, 3))
ggsave(file.path(o, "fig3b_pair_boxplots.png"), p_small,
       width = 1.9, height = 1.8, dpi = 300)
cat("Saved genus_pair_boxplots_by_coverage_log\n")
