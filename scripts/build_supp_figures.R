#!/usr/bin/env Rscript
# ============================================================
# Supplementary figures: FIGURES_AND_TABLES/SUPPFIG1 … SUPPFIG7, plus the
# 16S/shotgun overlap workbook.
#
# Numbered by first citation in the manuscript. Supplementary Tables 1 and 2 are
# separate workbooks written by scripts/build_abundance_workbook.R.
#
# Run from project root, after generate_figures.R:
#   Rscript scripts/build_supp_figures.R
# ============================================================
source("scripts/figure_assembly.R")

# Each supplementary figure that is already a finished vector panel is published
# unchanged: source panel -> published name.
supp_panels <- c(
  "supp1_organism_reads_decontam.pdf"       = "SUPPFIG1_organism_reads_decontam.pdf",
  "supp2_shotgun_contaminants.pdf"          = "SUPPFIG2_shotgun_contaminants.pdf",
  "supp3_coverage_sensitivity.pdf"          = "SUPPFIG3_coverage_sensitivity.pdf",
  "supp4_16S_contaminants.pdf"              = "SUPPFIG4_16S_contaminants.pdf",
  "kit_comparisons/supp5_16S_shotgun_genus_upset.pdf" = "SUPPFIG5_16S_shotgun_genus_upset.pdf",
  "kit_comparisons/supp6_pankit_gram.pdf"             = "SUPPFIG6_pankit_gram.pdf")
for (src in names(supp_panels)) copy_panel(src, supp_panels[[src]])

# ---- SUPPFIG7: assembly and MAG recovery (A-E) ----
stack_column(c("supp7a_assembly_quality.png",
               "supp7b_mag_recovery_rate.png",
               "supp7c_mag_quality_scatter.png",
               "supp7d_mag_tree.png",
               "supp7e_mag_cluster_upset.png"),
             10, "SUPPFIG7_assembly_mags.pdf")

# ---- Supplementary workbook: 16S vs shotgun overlap across cutoffs ----
# Also embedded as the Jaccard tabs of Supplementary Table 2.
copy_table("16S_shotgun_overlap_summary.xlsx", "16S_shotgun_overlap_summary.xlsx")

cat("Supplementary figures complete.\n")
