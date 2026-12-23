#!/usr/bin/env Rscript
# ============================================================
# Main figures: FIGURES_AND_TABLES/Figure_1.pdf … Figure_5.pdf, plus Table 1.
#
# Assembles panels written by the current run of scripts/generate_figures.R.
# This script only lays panels out; every number in them is computed upstream.
#
# Panel files are named for the figure and position they occupy here
# (fig2a_*, fig3b_*, …), so a panel's name says where it is published.
#
# Run from project root, after generate_figures.R:
#   Rscript scripts/build_main_figures.R
# ============================================================
source("scripts/figure_assembly.R")

# ---- Figure 1: DNA yield (A) over per-sample organism composition (B) ----
stack_column(c("fig1a_dna_yield.png",
               "fig1b_organism_composition.png"),
             7.5, "Figure_1.pdf")

# ---- Figure 2: bacterial read counts (A) and depth rarefaction (B) ----
# Each panel is followed by the legend strip that explains it.
fig2_panels <- c("fig2a_bacterial_reads.png",
                 "legend_decontam.png",
                 "fig2b_rarefaction.png",
                 "legend_kit.png")
fig2_h <- 8.5 / sapply(fig2_panels, aspect)
fig2 <- (read_panel(fig2_panels[1]) + labs(tag = "A")) /
  read_panel(fig2_panels[2]) /
  (read_panel(fig2_panels[3]) + labs(tag = "B")) /
  read_panel(fig2_panels[4]) +
  plot_layout(heights = fig2_h) & composite_theme
save_fig(fig2, "Figure_2.pdf", 8.5, sum(fig2_h))

# ---- Figure 3: 16S vs shotgun ----
# Single column, all rows the same width: tree (A); a shared legend strip;
# pair boxplots (B) beside the abundance scatter (C); taxonomic proximity of
# 16S-specific (D) and shotgun-specific (E) genera. These panels are drawn at
# print size (300 dpi), so each cell is its panel's native size and nothing is
# rescaled.
rows3 <- list(A = "fig3a_genus_tree.png",
              legend = "fig3_legend.png",
              BC = c("fig3b_pair_boxplots.png",
                     "fig3c_abundance_scatter.png"),
              DE = c("fig3d_displacement_16S.png",
                     "fig3e_displacement_shotgun.png"))
size3 <- lapply(rows3, function(r) sapply(r, inches))
row_w <- sapply(size3, function(s) sum(s[1, ]))
stopifnot(max(abs(row_w - row_w[1])) < .02)   # all rows must be the same width
row_h <- sapply(size3, function(s) max(s[2, ]))

fig3 <- tag_panel(rows3$A, "A") /
  read_panel(rows3$legend) /
  ((tag_panel(rows3$BC[1], "B") | tag_panel(rows3$BC[2], "C")) + plot_layout(ncol = 2)) /
  ((tag_panel(rows3$DE[1], "D") | tag_panel(rows3$DE[2], "E")) + plot_layout(ncol = 2)) +
  plot_layout(heights = row_h[c("A", "legend", "BC", "DE")]) &
  theme(plot.tag = element_text(face = "bold", size = 9),
        plot.tag.position = c(.01, .99),
        plot.margin = margin(24, 7, 7, 24))
save_fig(fig3, "Figure_3.pdf", row_w[1], sum(row_h))

# ---- Figure 4: extraction-kit effects ----
# Order follows the Results text: A PCoA, B pairwise kit PERMANOVA, C richness,
# D taxa shared among kits (UpSet), E taxa per sample by abundance class,
# F within-kit distances, then the kit legend (for A, C, E, F).
# B, D and E come from scripts/kit_comparisons.R.
fig4_panels <- c("fig4a_pcoa.png",
                 "fig4b_pairwise_permanova.png",
                 "fig4c_richness.png",
                 "fig4d_upset.png",
                 "fig4e_abundance_class.png",
                 "fig4f_within_kit_distance.png",
                 "legend_kit.png")
fig4_tags <- c(LETTERS[1:6], list(NULL))
fig4_h <- 8.5 / sapply(fig4_panels, aspect)
fig4 <- wrap_plots(Map(function(p, tg) read_panel(p) + labs(tag = tg),
                       fig4_panels, fig4_tags), ncol = 1) +
  plot_layout(heights = fig4_h) & composite_theme
save_fig(fig4, "Figure_4.pdf", 8.5, sum(fig4_h))

# ---- Figure 5: heatmap of prevalent, abundant taxa (single vector panel) ----
copy_panel("fig5_prevalent_taxa_heatmap.pdf", "Figure_5.pdf")

# ---- Table 1: sampling, extraction and sequencing design per host ----
copy_table("table1_design.csv", "Table_1.csv")

cat("Main figures complete.\n")
