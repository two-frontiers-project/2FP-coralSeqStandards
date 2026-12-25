#!/usr/bin/env Rscript
# 16S vs shotgun relative abundance for every shared genus within each of the
# 23 matched samples. Log axes for display; Pearson r on untransformed relative
# abundances, for all shared pairs and for pairs passing the Jaccard-optimal
# shotgun min_cov cutoff.
# Needs: Rscript scripts/build_16s_shotgun_comparison.R
suppressPackageStartupMessages(library(ggplot2))

d <- file.path("data_packet", "16S_vs_shotgun")
o <- "plots"
source("scripts/config.R")
cutoff <- JACCARD_OPTIMAL_CUTOFF
cut_str <- cutoff_label(cutoff)   # cutoff_label() comes from scripts/config.R

read_mat <- function(f) {
  x <- read.csv(file.path(d, f), row.names = 1, check.names = FALSE)
  as.matrix(x)
}
a <- read_mat("16S_genus_RA.csv")
s0 <- read_mat("shotgun_genus_mincov_0_RA.csv")
s_cut <- read_mat(paste0("shotgun_genus_mincov_", cut_str, "_RA.csv"))
stopifnot(ncol(a) == 23, setequal(colnames(a), colnames(s0)), setequal(colnames(a), colnames(s_cut)))
cm <- read.csv(file.path(d, "genus_crown_mapping.csv"), check.names = FALSE)
ph <- setNames(cm$phylum, cm$taxon)
ph[ph == ""] <- NA_character_  # no phylum: caught below

points <- list()
for (sample in colnames(a)) {
  shared <- intersect(rownames(a)[a[, sample] > 0], rownames(s0)[s0[, sample] > 0])
  if (!length(shared)) next
  points[[sample]] <- data.frame(
    sample = sample, taxon = shared,
    x = a[shared, sample], y = s0[shared, sample],
    passes_cutoff = shared %in% rownames(s_cut)[s_cut[, sample] > 0],
    stringsAsFactors = FALSE)
}
dat <- do.call(rbind, points)
rownames(dat) <- NULL
# Phylum colours come from the compact tree so they match within Figure 2.
pal_df <- read.csv(file.path(d, "genus_phylum_palette.csv"))
pal <- setNames(pal_df$colour, pal_df$phylum)
dat$phylum <- ph[dat$taxon]
if (anyNA(dat$phylum)) stop("Genera with no phylum: ", paste(unique(dat$taxon[is.na(dat$phylum)]), collapse = ", "))
# Phyla without a tree colour are grouped as Other.
dat$phylum[!dat$phylum %in% names(pal)] <- "Other"
pal <- pal[names(pal) %in% dat$phylum]
dat$below_cutoff <- !dat$passes_cutoff
stopifnot(all(dat$x > 0), all(dat$y > 0))

r_all <- cor(dat$x, dat$y, method = "pearson")
passing <- dat[dat$passes_cutoff, ]
r_pass <- cor(passing$x, passing$y, method = "pearson")
label <- sprintf("All shared: Pearson r = %.3f (n = %d)\nPassing cutoff: Pearson r = %.3f (n = %d)",
                 r_all, nrow(dat), r_pass, nrow(passing))

lims <- range(c(dat$x, dat$y), finite = TRUE)
p <- ggplot(dat, aes(x, y, color = phylum, alpha = below_cutoff)) +
  geom_abline(slope = 1, intercept = 0, lty = 2, color = "#777777", alpha = 1) +
  geom_point(size = 2.4) +
  scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
  annotate("text", x = lims[1] * 1.6, y = lims[2] / 1.5, label = label,
           hjust = 0, vjust = 1, size = 3.3, color = "black") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .2),
                     labels = c(`FALSE` = "Above shotgun cutoff", `TRUE` = "Below shotgun cutoff"),
                     name = NULL) +
  scale_color_manual(values = pal, drop = FALSE) +
  labs(x = "16S relative abundance per sample", y = "Shotgun relative abundance per sample",
       color = "Phylum") +
  theme_classic(base_size = 12) + theme(legend.position = "right")
for (ext in c("png", "pdf"))
  ggsave(file.path(o, paste0("genus_abundance_16S_vs_shotgun_shared_scatter.", ext)),
         p, width = 8, height = 6, dpi = 220)

# Small version for the Figure 2 layout; phylum legend is the tree's (same colours).
p_small <- ggplot(dat, aes(x, y, color = phylum, alpha = below_cutoff)) +
  geom_abline(slope = 1, intercept = 0, lty = 2, linewidth = .25, color = "#777777", alpha = 1) +
  geom_point(size = .5) +
  scale_x_log10(limits = lims) + scale_y_log10(limits = lims) + coord_equal() +
  annotate("text", x = lims[1] * 1.3, y = lims[2] / 1.2,
           label = sprintf("r = %.2f (all)\nr = %.2f (> cutoff)", r_all, r_pass),
           hjust = 0, vjust = 1, size = 1.7, color = "black") +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .2), guide = "none") +
  scale_color_manual(values = pal, guide = "none") +
  labs(x = "16S relative abundance", y = "Shotgun relative abundance") +
  theme_classic(base_size = 6) + theme(plot.margin = margin(4, 8, 2, 3))
ggsave(file.path(o, "fig3c_abundance_scatter.png"), p_small,
       width = 1.8, height = 1.8, dpi = 300)
cat("genus", label, "\n")
