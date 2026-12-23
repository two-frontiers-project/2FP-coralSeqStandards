#!/usr/bin/env Rscript
# Regenerate all data products and raw panel plots. Run from project root:
#   Rscript scripts/generate_figures.R
# Ends by assembling FIGURES_AND_TABLES: scripts/build_main_figures.R (Figures
# 1-5 and Table 1) and scripts/build_supp_figures.R (SUPPFIG1-7).
run <- function(script) {
  cat("\n==>", script, "\n")
  if (system2("Rscript", file.path("scripts", script)) != 0) stop(script, " failed")
}
# Every script sources scripts/config.R for its constants, so there is exactly
# one place to change a cutoff and no environment variables to keep in step.
source("scripts/config.R")
# Run stamp: the build scripts only accept panels written after this point.
file.create(file.path("plots", ".last_run"))

run("run_decontam.R")          # contaminant removal (shotgun + 16S)
run("figure_pipeline.R")      # shotgun / MAG panels 01-32
run("plot_rarefaction.R")      # rarefaction panels
run("plot_euk_threshold_heatmaps.R")  # eukaryote-only coverage threshold heatmaps
run("plot_bacterial_reads_decontam.R")

# 16S vs shotgun panels and workbook
run("build_16s_shotgun_comparison.R")
run("plot_16s_compact_genus_tree.R")
run("plot_16s_taxonomic_displacement.R")
run("build_16s_overlap_xlsx.R")       # before the boxplots, which mark its genus Jaccard optimum
run("plot_16s_pair_boxplots.R")
run("plot_16s_abundance_scatter.R")
run("plot_16s_shotgun_sample_correlation.R")  # 23 x 23 Spearman heatmap, 16S vs shotgun
run("plot_16s_contaminant_heatmap.R")

# Kit comparisons (pairwise PERMANOVA, UpSets, abundance classes, depth);
# writes the Figure 4 B/E/F print panels and plots/kit_comparisons/.
run("kit_comparisons.R")

# Robustness analyses: the paired/hierarchical design behind the kit
# PERMANOVA, and how far the conclusions depend on manual contaminant curation.
# Both print their results; permanova_design.R also writes a tidy summary.
run("permanova_design.R")
run("decontam_sensitivity.R")

run("table1_design.R")         # Table 1: design, yield and depth per host

# Final figures and tables, from this run's panels only
run("build_main_figures.R")        # Figures 1-5 and Table 1
run("build_supp_figures.R")        # SUPPFIG1-7 and the 16S overlap workbook
run("build_abundance_workbook.R")  # Supplementary Tables 1 and 2 (separate workbooks)
cat("\nAll panels and figures regenerated; 16S comparisons use Jaccard-optimal min_cov >",
    cutoff_label(JACCARD_OPTIMAL_CUTOFF), "\n")
