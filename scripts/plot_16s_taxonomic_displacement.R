#!/usr/bin/env Rscript
# Figure 3D/E: taxa detected by only one method at each rank, from genus up to
# phylum. Detected genera (16S: decontaminated genus table; shotgun: min_cov >
# the Jaccard-optimal cutoff; pooled across the 23 matched samples) are rolled up
# to their family, order, class and phylum; a taxon at a rank is method-specific
# if no genus detected by the other method belongs to it. Unnamed ranks are dropped.
# Needs: Rscript scripts/build_16s_shotgun_comparison.R
suppressPackageStartupMessages(library(ggplot2))

d <- file.path("data_packet", "16S_vs_shotgun")
o <- "plots"
source("scripts/config.R")
cutoff <- JACCARD_OPTIMAL_CUTOFF
cut_str <- cutoff_label(cutoff)   # cutoff_label() comes from scripts/config.R
ranks <- c("genus", "family", "order", "class", "phylum")

a <- read.csv(file.path(d, "16S_genus_RA.csv"), row.names = 1, check.names = FALSE)
s <- read.csv(file.path(d, paste0("shotgun_genus_mincov_", cut_str, "_RA.csv")), row.names = 1, check.names = FALSE)
stopifnot(ncol(a) == 23, setequal(colnames(a), colnames(s)))
A <- rownames(a)[rowSums(a > 0) > 0]
S <- rownames(s)[rowSums(s > 0) > 0]

read_tax <- function(f) {
  x <- read.csv(file.path(d, f), stringsAsFactors = FALSE)
  x[is.na(x)] <- ""
  x[!duplicated(x$genus), ranks]
}
tax16 <- read_tax("16S_genus_taxonomy.csv")
taxshot <- read_tax("shotgun_genus_taxonomy.csv")
stopifnot(all(A %in% tax16$genus), all(S %in% taxshot$genus))

rows <- do.call(rbind, lapply(ranks, function(r) {
  x <- unique(tax16[[r]][tax16$genus %in% A]); x <- x[nzchar(x)]
  y <- unique(taxshot[[r]][taxshot$genus %in% S]); y <- y[nzchar(y)]
  data.frame(rank = r, n16 = length(x), nshot = length(y), shared = length(intersect(x, y)),
             only16 = length(setdiff(x, y)), onlyshot = length(setdiff(y, x)))
}))
rows$rank <- factor(rows$rank, levels = ranks)
cat("Method-specific taxa by rank (shotgun min_cov >", cut_str, "):\n"); print(rows, row.names = FALSE)

plot_one <- function(n_only, n_total, file_stub, fig3_stub, title, ylab) {
  tab <- data.frame(rank = rows$rank, count = n_only, percent = 100 * n_only / n_total)
  tab$label <- sprintf("%d\n(%.0f%%)", tab$count, tab$percent)
  ymax <- max(tab$count) * 1.3
  p <- ggplot(tab, aes(rank, count)) +
    geom_col(width = .72, fill = "grey60", color = "white") +
    geom_text(aes(label = label), vjust = -.15, size = 2.6, lineheight = .85) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = "Taxonomic rank", y = ylab, title = title,
         subtitle = sprintf("Shotgun taxa at min_cov > %s; %% of that method's taxa at each rank", cut_str)) +
    theme_classic(base_size = 8) +
    theme(plot.title = element_text(size = 9), plot.subtitle = element_text(size = 6.5))
  for (ext in c("png", "pdf"))
    ggsave(file.path(o, paste0(file_stub, ".", ext)), p, width = 4, height = 3, dpi = 300)

  # Small version for the Figure 3 layout.
  p_small <- ggplot(tab, aes(rank, count)) +
    geom_col(width = .72, fill = "grey60", color = "white") +
    geom_text(aes(label = label), vjust = -.15, size = 1.6, lineheight = .8) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = NULL, y = ylab, title = title) +
    theme_classic(base_size = 6) +
    theme(plot.title = element_text(size = 6.5), axis.text.x = element_text(angle = 40, hjust = 1),
          plot.margin = margin(4, 3, 2, 10))
  ggsave(file.path(o, paste0(fig3_stub, ".png")), p_small, width = 1.85, height = 1.6, dpi = 300)
}
plot_one(rows$only16, rows$n16, "genus_taxonomic_displacement_16S_specific",
         "fig3d_displacement_16S", "16S-only", "Taxa detected only by 16S")
plot_one(rows$onlyshot, rows$nshot, "genus_taxonomic_displacement_shotgun_specific",
         "fig3e_displacement_shotgun", "Shotgun-only", "Taxa detected only by shotgun")
