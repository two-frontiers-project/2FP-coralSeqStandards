# ============================================================
# Analysis constants. THE single source of truth: every script sources this
# file instead of declaring its own copy, so a cutoff cannot drift between a
# figure and the supplementary table that is meant to match it.
# ============================================================

# Shotgun detection cutoff for all 16S comparison figures and downstream
# analyses: minimum unique genomic coverage (min_cov). 0.0005 = 0.05%, the
# genus-level Jaccard optimum against 16S on a 0.01%-step grid from 0.01% to
# 10%. scripts/build_16s_shotgun_comparison.R re-derives the optimum on that
# grid and stops if it no longer equals this value.
JACCARD_OPTIMAL_CUTOFF <- 0.0005

# Presence/absence gate used by the non-16S panels and by the prevalence rule.
MIN_COV_THRESHOLD <- 0.001

# A taxon must be detected in at least this many samples (at MIN_COV_THRESHOLD)
# to enter the Figure 4 / Figure 5 tables.
MIN_TAXA_SAMPLE_PREVALENCE <- 3L

# Relative-abundance class boundaries (kit_comparisons.R panel E).
ABUNDANT_RA <- 0.01
RARE_RA <- 0.001

# Cutoff grid searched when optimising the shotgun cutoff against 16S:
# 0.01% to 10% in 0.01% steps. Kept here so the overlap workbook and the
# comparison script cannot search different grids and report different optima.
CUTOFF_GRID <- seq(1e-4, 0.1, by = 1e-4)

# Printable form of a cutoff (no scientific notation), for filenames and labels.
cutoff_label <- function(x) format(x, scientific = FALSE, trim = TRUE)

# Cutoff as a percentage string for figure labels, e.g. 0.0005 -> "0.05%".
cutoff_pct <- function(x) paste0(format(100 * x, scientific = FALSE, trim = TRUE), "%")

# The cutoff must be a point on the grid it was optimised over (float-safe).
stopifnot(min(abs(CUTOFF_GRID - JACCARD_OPTIMAL_CUTOFF)) < 1e-12)
