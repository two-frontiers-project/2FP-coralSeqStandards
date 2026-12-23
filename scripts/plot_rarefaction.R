#!/usr/bin/env Rscript
# Figure 2B: bacterial richness versus sequencing depth, expressed as bacterial
# reads. Input is the GTDB r232 XTree rarefaction of all 141 libraries
# (subsampled to 1-150M read pairs, 3 replicates each), aligned exactly as the
# main table. Contaminants are the references removed by scripts/run_decontam.R;
# richness is the number of bacterial references with min_cov > the
# Jaccard-optimal cutoff.

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ggplot2)
  library(scales)
})

data_dir <- "data_packet"
plot_dir <- "plots"
source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF
loccode_of <- function(x) str_extract(x, "(?<=_)[A-Z][0-9]+[A-D](?=_)")

source("scripts/read_sample_metadata.R")
meta <- as.data.table(read_sample_metadata())
kit_short_map <- c("MolYsis Microbiome Kit" = "MolYsis",
                   "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
                   "QIAGEN Blood & Tissue DNA Kit" = "Blood & Tissue",
                   "QIAGEN PowerSoil DNA Kit" = "PowerSoil")
kit_fill <- c(`Blood & Tissue` = "#00A087", PowerSoil = "#7E6148",
              AllPrep = "#4DBBD5", MolYsis = "#E64B35")
stopifnot(all(meta$kit_full %in% names(kit_short_map)))
meta[, kit := factor(unname(kit_short_map[kit_full]), levels = names(kit_fill))]
host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")
stopifnot(setequal(meta$species, host_order))

# Contaminants: every reference run_decontam.R removed from the full-depth table.
removed <- fread(file.path(data_dir, "decontam", "shotgun_removed_contaminant_rows.csv"),
                 select = "Reference")
contam_refs <- unique(removed$Reference)
full_refs <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged.csv.gz"),
                   select = c("dataset", "Reference"), showProgress = FALSE)[
  dataset == "baseline_bac_taxonomy_covs", unique(Reference)]

raref <- fread(file.path(data_dir, "alignment", "xtree_r232_2026",
                         "rarefaction_xtree_r232_mincov_gt0.csv.gz"),
               select = c("sample", "Reference", "domain", "min_cov", "Num_reads_est",
                          "depth", "replicate"),
               showProgress = FALSE)
# Every subsampled reference was judged by run_decontam.R at full depth.
stopifnot(all(unique(raref$Reference) %in% full_refs))
raref <- raref[domain == "d__Bacteria" & !(Reference %chin% contam_refs)]
raref[, loccode := loccode_of(sample)]
stopifnot(!anyNA(raref$loccode), all(raref$loccode %in% meta$loccode))

per_rep <- raref[, .(bac_reads = sum(Num_reads_est),
                     richness = sum(min_cov > JACCARD_OPTIMAL_CUTOFF)),
                 by = .(sample, loccode, depth, replicate)]
stopifnot(per_rep[, uniqueN(replicate), by = .(sample, depth)]$V1 == 3L,
          uniqueN(per_rep$sample) == 141L)
# Replicates averaged within each library, then summarized across libraries.
per_lib <- per_rep[, .(bac_reads = mean(bac_reads), richness = mean(richness)),
                   by = .(sample, loccode, depth)]
per_lib <- merge(per_lib, meta[, .(loccode, kit, host = species)], by = "loccode")
per_lib[, host := factor(host, levels = host_order)]


# Console: saturation against a fixed reference depth (30M read pairs), using
# only libraries subsampled to that depth, so shallow libraries are not at 100%
# by construction.
REF_DEPTH <- 3e7
ref <- per_lib[depth == REF_DEPTH & richness > 0, .(sample, ref_rich = richness)]
sat <- merge(per_lib[depth <= REF_DEPTH], ref, by = "sample")
sat[, pct := 100 * richness / ref_rich]
cat("Libraries subsampled to 30M:", uniqueN(sat$sample),
    "| median bacterial reads and % of 30M richness by depth:\n")
print(sat[, .(n = .N, bac_reads = round(median(bac_reads)), pct = round(median(pct), 1)),
          by = depth][order(depth)])
cat("Bacterial read fraction by kit (median over libraries and depths):\n")
print(per_lib[, .(frac = signif(median(bac_reads / depth), 3)), by = kit])

# Console: the richness statistics quoted in the Results. These depend on the
# coverage cutoff (bacterial read counts above do not), so they are printed here
# rather than carried as literals in the text.
own_max <- per_lib[, .(max_depth = max(depth)), by = sample]
own <- merge(per_lib, own_max, by = "sample")[depth == max_depth,
                                              .(sample, own_rich = richness)]
sat_own <- merge(per_lib, own, by = "sample")[own_rich > 0]
sat_own[, pct_own := 100 * richness / own_rich]
cat("Mean % of each library's deepest-subsample richness, by depth:\n")
print(sat_own[depth %in% c(1e6, 1e7, 2e7),
              .(n = .N, mean_pct = round(mean(pct_own), 1)), by = depth][order(depth)])
cv <- per_rep[, .(cv = 100 * sd(richness) / mean(richness)), by = .(sample, depth)][
  is.finite(cv)]
cat("Median replicate CV in richness (%), by depth:\n")
print(cv[, .(n = .N, median_cv = round(median(cv), 1)), by = depth][order(depth)])
# Console: saturation in the deepest libraries, as quoted in the Results.
deep_libs <- own_max[max_depth >= 5e7, sample]
gain <- merge(per_lib[sample %chin% deep_libs & depth == 3e7, .(sample, r30 = richness)],
              merge(per_lib, own_max, by = "sample")[
                sample %chin% deep_libs & depth == max_depth,
                .(sample, r_deep = richness, max_depth)], by = "sample")
gain[, pct_gain := 100 * (r_deep - r30) / r30]
cat("Libraries subsampled to >= 50M:", nrow(gain),
    "| median % richness gained beyond 30M:", round(median(gain$pct_gain), 1), "\n")
gain[, loccode := loccode_of(sample)]
print(merge(gain, meta[, .(loccode, kit, host = species)], by = "loccode")[
  order(-pct_gain), .(loccode, host, kit, r30 = round(r30, 1),
                      r_deep = round(r_deep, 1), max_depth, pct_gain = round(pct_gain, 1))])

deep <- merge(per_lib, own_max, by = "sample")[depth == max_depth]
cat("Mean richness at 1M vs each library's deepest subsample, by host:\n")
print(merge(per_lib[depth == 1e6, .(rich_1M = round(mean(richness), 1)), by = host],
            deep[, .(rich_deepest = round(mean(richness), 1)), by = host],
            by = "host")[order(host)])

# One line per library (replicate means), so every curve follows a fixed set of
# reads; kit means would change library composition as shallow libraries drop out.
setorder(per_lib, sample, depth)
p <- ggplot(per_lib, aes(bac_reads, richness, color = kit, group = sample)) +
  geom_line(linewidth = .3, alpha = .6) +
  geom_point(size = .5, alpha = .7) +
  facet_wrap(~ host, nrow = 1) +
  scale_x_log10(breaks = 10^(3:6), labels = c("1K", "10K", "100K", "1M")) +
  scale_color_manual(values = kit_fill, drop = FALSE, guide = "none") +
  labs(x = "Bacterial reads", y = "Bacterial richness") +
  theme_classic(base_size = 8) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "italic", size = 7),
        panel.spacing.x = unit(8, "pt"),
        plot.margin = margin(5, 10, 5, 5))
ggsave(file.path(plot_dir, "fig2b_rarefaction.pdf"),
       p, width = 8.5, height = 2.4, device = cairo_pdf)
ggsave(file.path(plot_dir, "fig2b_rarefaction.png"),
       p, width = 8.5, height = 2.4, dpi = 300)

kit_legend <- data.frame(kit = factor(names(kit_fill), levels = names(kit_fill)))
p_kit_legend <- ggplot(kit_legend, aes(x = kit, y = 1, color = kit)) +
  geom_point(size = 2, alpha = 0) +  # legend only; the points themselves are not drawn
  scale_color_manual(values = kit_fill, name = "Kit",
                     guide = guide_legend(override.aes = list(alpha = 1))) +
  theme_void(base_size = 8) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8),
        legend.margin = margin(0, 0, 0, 0))
ggsave(file.path(plot_dir, "legend_kit.png"), p_kit_legend,
       width = 8.5, height = 0.38, dpi = 300)
ggsave(file.path(plot_dir, "legend_kit.pdf"), p_kit_legend,
       width = 8.5, height = 0.38, device = cairo_pdf)

cat("Saved Figure 2B rarefaction at min_cov >", JACCARD_OPTIMAL_CUTOFF, "\n")
