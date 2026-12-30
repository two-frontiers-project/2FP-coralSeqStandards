#!/usr/bin/env Rscript
# Kit comparisons: pairwise PERMANOVA, UpSet plots, abundance classes and pan-kit
# recovery by Gram type (Figure 4B, D, E; Supplementary Figures 5-7E).
# Run from the repository root:
#   Rscript scripts/kit_comparisons.R
# Needs: scripts/run_decontam.R outputs. Writes plots only, to plots/kit_comparisons/.
#
# Shared bacterial table = the Figure 4 table: decontaminated baseline XTree
# bacteria, taxa present in >= 3 samples at min_cov > 0.001, detected at the
# pooled genus Jaccard-optimal cutoff (min_cov > 0.0005), abundance =
# Coverage_est. One library per extract (135; the 6 re-sequenced pilot libraries
# are dropped after the prevalence filter), as in Figure 4.
#
#   (c) pan-kit microbiome: per-host union of taxa across kits; % recovered per
#       sample, split by Gram type
#   (d) UpSet plots: kits within each host; MAG clusters by kit; 16S vs shotgun genera
#   (e) abundant / intermediate / rare taxa per sample (1% and 0.1% cutoffs)
#   (f) pairwise kit PERMANOVA within each host

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ggplot2)
  library(ggbeeswarm)
  library(patchwork)
  library(vegan)
  library(permute)
  library(scales)
})

data_dir <- "data_packet"
out_dir <- file.path("plots", "kit_comparisons")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF, MIN_COV_THRESHOLD, etc.
PREV_CUTOFF <- MIN_COV_THRESHOLD

save_plot <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h,
         device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("  Saved:", name, "\n")
}
loccode_of <- function(x) str_extract(x, "(?<=_)[A-Z][0-9]+[A-D](?=_)")

kit_short_map <- c("MolYsis Microbiome Kit" = "MolYsis",
                   "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
                   "QIAGEN Blood & Tissue DNA Kit" = "Blood&Tissue",
                   "QIAGEN PowerSoil DNA Kit" = "PowerSoil")
kit_order <- unname(kit_short_map)
kit_fill <- c(MolYsis = "#E64B35", AllPrep = "#4DBBD5",
              `Blood&Tissue` = "#00A087", PowerSoil = "#7E6148")
# Host labels match the other Figure 4 panels (scripts/figure_pipeline.R).
host_map <- c("Acropora sp." = "Acropora sp.",
              "Stylophora pistillata" = "Stylophora pistillata",
              "Millepora dichotoma" = "Millepora dichotoma",
              "Pocillopora favosa" = "Pocillopora favosa",
              "Sclerophytum leptoclados" = "Sclerophytum leptoclados")
host_order <- unname(host_map)

theme_r <- function() {
  theme_classic(base_size = 9) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.position = "bottom")
}

# ---- Metadata -------------------------------------------------------------
source("scripts/read_sample_metadata.R")
meta <- as.data.table(read_sample_metadata(design = TRUE))
stopifnot(all(meta$kit_full %in% names(kit_short_map)),
          all(meta$species %in% names(host_map)))
# fragment and colony come from read_sample_metadata(design = TRUE) (NA for the two
# fragment-unknown libraries, whose fragment of origin is unknown).
meta[, `:=`(kit = factor(unname(kit_short_map[kit_full]), levels = kit_order),
            host = factor(unname(host_map[species]), levels = host_order))]

# ---- Shared bacterial table (Figure 4 definition) ---------------------------
bac <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv"),
             select = c("sample", "dataset", "Reference", "Coverage_est", "min_cov",
                        "domain", "phylum", "class", "order", "species"),
             showProgress = FALSE)
bac <- bac[dataset == "baseline_bac_taxonomy_covs"]
bac[, sample_id := sub("\\.cov$", "", sample)]
bac[, loccode := loccode_of(sample_id)]
stopifnot(!anyNA(bac$loccode), uniqueN(bac$sample_id) == 141L,
          all(bac$loccode %in% meta$loccode))

prev <- bac[min_cov > PREV_CUTOFF, .(n = uniqueN(sample_id)), by = species]
keep_species <- prev[n >= MIN_TAXA_SAMPLE_PREVALENCE, species]
# Kit comparisons use one library per extract: the six re-sequenced (repeat)
# libraries are dropped after the prevalence filter, which uses all libraries.
stopifnot(sum(is_repeat_library(unique(bac$sample_id))) == 6L)
bac <- bac[!is_repeat_library(sample_id)]
det <- bac[species %chin% keep_species & min_cov > JACCARD_OPTIMAL_CUTOFF]
det <- merge(det, meta[, .(loccode, kit, host, fragment)], by = "loccode")
det[, ra := Coverage_est / sum(Coverage_est), by = sample_id]
stopifnot(!anyNA(det$ra), det[, anyDuplicated(Reference), by = sample_id][, all(V1 == 0)])

samples <- merge(unique(bac[, .(sample_id, loccode)]),
                 meta[, .(loccode, kit, host, fragment, fragment_unknown)], by = "loccode")
samples[, has_bac := sample_id %in% det$sample_id]
cat("Samples:", nrow(samples), "| with >=1 detected taxon:", sum(samples$has_bac),
    "| taxa:", uniqueN(det$Reference), "\n")
print(dcast(samples, host ~ kit, value.var = "sample_id", fun.aggregate = length))

# Gram type: shared rules in scripts/gram_type.R (also used by Figure 5).
source("scripts/gram_type.R")
taxa <- unique(det[, .(Reference, domain,
                       phylum = str_remove(phylum, "^p__"),
                       class = str_remove(class, "^c__"),
                       order = str_remove(order, "^o__"))])
stopifnot(!anyDuplicated(taxa$Reference))
taxa[, gram := gram_type(domain, phylum, class, order)]
det <- merge(det, taxa[, .(Reference, gram)], by = "Reference")
cat("Gram assignment by phylum and class (taxa):\n")
print(taxa[, .N, by = .(gram, phylum, class)][order(gram, phylum, class)], nrows = 200)

# Box per category within each kit, kits side by side; points coloured by host.
host_colors <- c("Acropora sp." = "#D95F02", "Stylophora pistillata" = "#66A61E",
                 "Millepora dichotoma" = "#1B9E77", "Pocillopora favosa" = "#7570B3",
                 "Sclerophytum leptoclados" = "#E7298A")
within_kit_boxes <- function(dt, x, y, y_lab, x_lab = NULL) {
  ggplot(dt, aes(.data[[x]], .data[[y]])) +
    geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3, fill = NA) +
    geom_quasirandom(aes(color = host), width = 0.2, size = 0.9, alpha = 0.85) +
    facet_wrap(~ kit, nrow = 1) +
    scale_color_manual(values = host_colors, name = NULL,
                       guide = guide_legend(nrow = 2, override.aes = list(size = 2))) +
    labs(x = x_lab, y = y_lab) +
    theme_r() + theme(legend.text = element_text(face = "italic"))
}

# ======================================================================
# (c) Pan-kit microbiome
# ======================================================================
cat("\n(c) Pan-kit microbiome\n")
pan <- unique(det[, .(host, Reference, gram)])
pan_n <- pan[, .(pan_n = .N), by = .(host, gram)]
pan_n <- rbind(pan_n, pan[, .(gram = "All taxa", pan_n = .N), by = host])
print(dcast(pan_n, host ~ gram, value.var = "pan_n"))

gram_levels <- c("All taxa", "Gram-positive", "Gram-negative")
gram_short <- c("All taxa" = "All", "Gram-positive" = "Gram+", "Gram-negative" = "Gram\u2212")
per_sample <- unique(det[, .(sample_id, host, Reference, gram)])
rec <- rbind(per_sample[, .(n = .N), by = .(sample_id, host, gram)],
             per_sample[, .(gram = "All taxa", n = .N), by = .(sample_id, host)])
grid_s <- CJ(sample_id = samples$sample_id, gram = gram_levels)
grid_s <- merge(grid_s, samples[, .(sample_id, host, kit)], by = "sample_id")
rec <- merge(grid_s, rec[, .(sample_id, gram, n)], by = c("sample_id", "gram"), all.x = TRUE)
rec[is.na(n), n := 0L]
rec <- merge(rec, pan_n, by = c("host", "gram"))
rec[, pct := 100 * n / pan_n]
rec[, gram := factor(unname(gram_short[gram]), levels = unname(gram_short))]
cat("Median % of host pan-kit taxa per sample:\n")
print(dcast(rec[, .(med = round(median(pct), 1)), by = .(kit, gram)], kit ~ gram, value.var = "med"))

# One panel per host; within each kit, boxes for all taxa / Gram+ / Gram- side
# by side (fill = taxon group), points are samples.
p_c1 <- ggplot(rec, aes(kit, pct, fill = gram)) +
  geom_boxplot(outlier.shape = NA, width = 0.75, linewidth = 0.3,
               position = position_dodge(width = 0.8)) +
  geom_point(size = 0.5, alpha = 0.6, color = "black",
             position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8, seed = 1)) +
  facet_wrap(~ host, nrow = 1) +
  scale_fill_manual(values = setNames(c("grey85", "#7B3294", "#E08214"), unname(gram_short)),
                    labels = c("All taxa", "Gram-positive", "Gram-negative"), name = NULL) +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = "% of host taxa detected\n(all kits pooled)") +
  theme_classic(base_size = 8) +
  theme(strip.background = element_rect(fill = "white", color = "black"),
        strip.text = element_text(face = "bold", size = 6.5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
        legend.position = "bottom",
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
save_plot(p_c1, "supp6_pankit_gram", 8.5, 2.8)

# ======================================================================
# (d) UpSet plots
# ======================================================================
cat("\n(d) UpSet plots\n")
# Same construction as make_upset() in scripts/figure_pipeline.R.
make_upset <- function(mat, sets, title = NULL, max_bars = 15, bar_fill = "#2C5F8A",
                       y_title = "Intersection size") {
  sub <- as.data.frame(mat[, sets, drop = FALSE])
  combos <- aggregate(rep(1, nrow(sub)), by = as.list(sub), FUN = sum)
  names(combos)[ncol(combos)] <- "size"
  combos <- combos[rowSums(combos[, sets, drop = FALSE]) > 0, ]
  combos <- head(combos[order(-combos$size), ], max_bars)
  combos$id <- seq_len(nrow(combos))
  dots <- do.call(rbind, lapply(seq_len(nrow(combos)), function(i)
    data.frame(id = combos$id[i], set = sets, member = unlist(combos[i, sets]))))
  dots$set_y <- match(dots$set, rev(sets))
  segs <- aggregate(set_y ~ id, data = dots[dots$member == 1, ],
                    FUN = function(v) c(min(v), max(v)))
  segs <- data.frame(id = segs$id, ymin = segs$set_y[, 1], ymax = segs$set_y[, 2])
  x_lim <- c(0.4, max(combos$id) + 0.6)
  p_bar <- ggplot(combos, aes(id, size)) +
    geom_col(fill = bar_fill, width = 0.6) +
    geom_text(aes(label = size), vjust = -0.3, size = 6 / .pt) +
    scale_x_continuous(limits = x_lim) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(y = y_title, title = title) +
    theme_classic(base_size = 8) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          plot.title = element_text(face = "bold", size = 8))
  p_dots <- ggplot() +
    geom_segment(data = segs, aes(x = id, xend = id, y = ymin, yend = ymax),
                 linewidth = 0.6, color = "grey30") +
    geom_point(data = dots[dots$member == 1, ], aes(id, set_y), size = 1.8,
               color = bar_fill) +
    geom_point(data = dots[dots$member == 0, ], aes(id, set_y), size = 1.8,
               color = "grey85") +
    scale_x_continuous(limits = x_lim) +
    scale_y_continuous(breaks = seq_along(sets), labels = rev(sets),
                       limits = c(0.5, length(sets) + 0.5)) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank())
  wrap_elements(full = p_bar / p_dots + plot_layout(heights = c(2, 1.3)))
}

# Element x kit 0/1 membership matrix with all four kit columns.
kit_matrix <- function(element, kit) {
  u <- unique(data.table(element = element, kit = as.character(kit)))
  m <- matrix(0L, uniqueN(u$element), length(kit_order),
              dimnames = list(unique(u$element), kit_order))
  m[cbind(u$element, u$kit)] <- 1L
  m
}

# (d-i) taxa by kit within each host (all samples; set labels give n samples)
up_hosts <- lapply(host_order, function(h) {
  d <- det[host == h]
  n_by_kit <- samples[host == h, .N, by = kit][order(kit)]
  hk <- as.character(n_by_kit$kit)
  m <- kit_matrix(d$Reference, d$kit)[, hk, drop = FALSE]
  colnames(m) <- paste0(hk, " (n=", n_by_kit$N, ")")
  make_upset(m, colnames(m), title = h, max_bars = 12,
             y_title = if (h == host_order[1]) "Intersection size" else NULL)
})
p_d1 <- wrap_plots(up_hosts, nrow = 1)
save_plot(p_d1, "d1_upset_taxa_by_kit_per_host", 16, 3.4)

# Console: the single-kit statistics quoted in the Results. A taxon is counted
# once per host, as detected by one kit or by several in that host.
hk <- det[, .(n_kits = uniqueN(kit), max_ra = max(ra)), by = .(host, Reference)]
hk[, group := fifelse(n_kits == 1L, "one kit only", "two or more kits")]
cat("Taxa detected by only one kit, per host:\n")
print(hk[, .(taxa = .N, single_kit = sum(n_kits == 1L),
             pct_single = round(100 * mean(n_kits == 1L), 1)), by = host][order(host)])
cat("Single-kit taxa by the kit that detected them (count, % of the host's single-kit taxa):\n")
sk <- det[, .(kits = list(unique(as.character(kit)))), by = .(host, Reference)][lengths(kits) == 1L]
sk[, kit := factor(unlist(kits), levels = kit_order)]
print(dcast(sk[, .N, by = .(host, kit)][, pct := round(100 * N / sum(N), 1), by = host],
            host ~ kit, value.var = "N", fill = 0L))
print(dcast(sk[, .N, by = .(host, kit)][, pct := round(100 * N / sum(N), 1), by = host],
            host ~ kit, value.var = "pct", fill = 0))
cat("Share never exceeding 1% relative abundance in any sample:\n")
print(hk[, .(taxa = .N, pct_below_1pct = round(100 * mean(max_ra < 0.01), 1)), by = group])

# (d-ii) dereplicated MAG clusters by kit (same mapping as the MAG tree panel)
derep <- fread(file.path(data_dir, "mags", "dereplication", "map_input_to_reps.tsv"),
               header = FALSE, col.names = c("input_mag", "representative",
                                             "dist_to_rep", "next_rep", "dist_next"))
source("scripts/mag_clusters.R")  # bacterial clusters only (no-marker host bins dropped)
derep <- derep[input_mag %in% mag_cluster_table(data_dir)[bacterial == TRUE, input_mag]]
derep[, loccode := loccode_of(input_mag)]
cat("MAG inputs without a sample code (co-assemblies, dropped):",
    sum(is.na(derep$loccode)), "\n")
derep <- merge(derep[!is.na(loccode)], meta[, .(loccode, kit)], by = "loccode")
mag_m <- kit_matrix(derep$representative, derep$kit)
cat("MAG clusters:", nrow(mag_m), "| single-kit:", sum(rowSums(mag_m) == 1),
    "| multi-kit:", sum(rowSums(mag_m) > 1), "\n")
save_plot(make_upset(mag_m, kit_order, title = "Dereplicated MAG clusters"),
          "d2_upset_mag_clusters_by_kit", 5, 4)

# (d-iii) 16S vs shotgun genera across the paired samples
cmp_dir <- file.path(data_dir, "16S_vs_shotgun")
n_pairs <- nrow(fread(file.path(cmp_dir, "sample_matching.csv")))
stopifnot(n_pairs > 0)
g16 <- fread(file.path(cmp_dir, "16S_genus_counts.csv"))$taxon
sg_max <- fread(file.path(cmp_dir, "shotgun_genus_max_min_cov.csv"))
sg_all <- sg_max[max_min_cov > 0, taxon]
sg_cut <- sg_max[max_min_cov > JACCARD_OPTIMAL_CUTOFF, taxon]
cat("16S genera:", length(g16), "| shotgun genera (any coverage):", length(sg_all),
    "| shotgun genera (> cutoff):", length(sg_cut),
    "| 16S genera found by shotgun (any / > cutoff):",
    length(intersect(g16, sg_all)), "/", length(intersect(g16, sg_cut)), "\n")
gen <- union(g16, sg_all)
# The cutoff in the set label is derived from the constant, never written out by
# hand: a hardcoded label silently goes stale when the cutoff changes.
gm <- cbind(gen %in% g16, gen %in% sg_all, gen %in% sg_cut) * 1L
colnames(gm) <- c("16S", "Shotgun (any coverage)",
                  paste0("Shotgun (> ", cutoff_pct(JACCARD_OPTIMAL_CUTOFF), " coverage)"))
save_plot(make_upset(gm, colnames(gm), title = paste0("Genera, ", n_pairs, " paired samples"),
                     max_bars = 10),
          "supp5_16S_shotgun_genus_upset", 5, 4)

# ======================================================================
# (e) Abundant vs rare taxa
# ======================================================================
cat("\n(e) Abundant / rare taxa\n")
# Kits side by side within each abundance class; points coloured by host.
by_class_boxes <- function(dt, y, y_lab, x_lab = NULL) {
  ggplot(dt, aes(kit, .data[[y]])) +
    geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3, fill = NA) +
    geom_quasirandom(aes(color = host), width = 0.2, size = 0.9, alpha = 0.85) +
    facet_wrap(~ ab_class, nrow = 1, scales = "free_y") +
    scale_color_manual(values = host_colors, name = NULL,
                       guide = guide_legend(nrow = 2, override.aes = list(size = 2))) +
    labs(x = x_lab, y = y_lab) +
    theme_r() + theme(legend.text = element_text(face = "italic"),
                      axis.text.x = element_text(angle = 45, hjust = 1))
}
# Taxa per sample in each class; samples with no taxa in a class count as 0.
count_by_class <- function(cls, levels) {
  d <- det[, .(sample_id, ab_class = factor(cls, levels = levels))]
  x <- d[, .(n = .N), by = .(sample_id, ab_class)]
  x <- merge(CJ(sample_id = samples$sample_id, ab_class = factor(levels, levels = levels)),
             x, by = c("sample_id", "ab_class"), all.x = TRUE)
  x[is.na(n), n := 0L]
  x <- merge(x, samples[, .(sample_id, host, kit)], by = "sample_id")
  stopifnot(x[, sum(n)] == nrow(det))
  x
}

# Fixed cutoffs: abundant >= 1%, rare < 0.1% of the sample's bacterial abundance.
ab_levels <- c("Abundant (≥1%)", "Intermediate (0.1–1%)", "Rare (<0.1%)")
ab <- count_by_class(fcase(det$ra >= ABUNDANT_RA, ab_levels[1],
                           det$ra >= RARE_RA, ab_levels[2],
                           default = ab_levels[3]), ab_levels)
print(dcast(ab[, .(med = median(n)), by = .(kit, ab_class)], kit ~ ab_class, value.var = "med"))
save_plot(by_class_boxes(ab, "n", "Taxa per sample"), "e1_abundant_rare_richness", 7, 3.4)

# Data-driven cutoffs: quartiles of relative abundance pooled over every
# detection (sample x taxon) in the table, highest quartile first.
qs <- quantile(det$ra, c(0.25, 0.5, 0.75), names = FALSE)
pct_lab <- function(v) paste0(signif(100 * v, 2), "%")
q_levels <- c(paste0("Top quartile (≥", pct_lab(qs[3]), ")"),
              paste0("Q3 (", pct_lab(qs[2]), "–", pct_lab(qs[3]), ")"),
              paste0("Q2 (", pct_lab(qs[1]), "–", pct_lab(qs[2]), ")"),
              paste0("Bottom quartile (<", pct_lab(qs[1]), ")"))
cat("Relative-abundance quartile cutoffs (%):", signif(100 * qs, 3), "\n")
abq <- count_by_class(fcase(det$ra >= qs[3], q_levels[1], det$ra >= qs[2], q_levels[2],
                            det$ra >= qs[1], q_levels[3], default = q_levels[4]), q_levels)
print(dcast(abq[, .(med = median(n)), by = .(kit, ab_class)], kit ~ ab_class, value.var = "med"))
save_plot(by_class_boxes(abq, "n", "Taxa per sample"), "e1b_abundance_quartile_richness", 8.5, 3.4)

# ======================================================================
# (f) Pairwise kit PERMANOVA within each host (Figure 4A distances)
# ======================================================================
cat("\n(f) Pairwise PERMANOVA\n")
wide <- dcast(det, sample_id ~ Reference, value.var = "Coverage_est", fill = 0)
mat <- as.matrix(wide[, -1]); rownames(mat) <- wide$sample_id
bray <- as.matrix(vegdist(decostand(mat, method = "hellinger"), method = "bray"))
# Same design as the Figure 4A model: the two fragment-unknown libraries are left
# out, re-sequenced repeat libraries are left out (one library per extract),
# permutation is restricted to within a coral fragment, and only fragments
# contributing both kits of the pair can inform the test. A pair
# that leaves too little paired material is reported as not tested ("n.t.")
# rather than tested under a design the data do not support.
pairs <- combn(kit_order, 2, simplify = FALSE)
pw <- rbindlist(lapply(host_order, function(h) rbindlist(lapply(pairs, function(pr) {
  s <- samples[host == h & kit %in% pr & has_bac == TRUE & fragment_unknown == FALSE &
                 !is_repeat_library(sample_id)]
  s <- s[, if (uniqueN(kit) == 2) .SD, by = fragment]
  n1 <- sum(s$kit == pr[1]); n2 <- sum(s$kit == pr[2])
  res <- data.table(host = h, kit1 = pr[1], kit2 = pr[2], n1 = n1, n2 = n2,
                    R2 = NA_real_, p = NA_real_)
  if (n1 >= 2 && n2 >= 2 && nrow(s) >= 4) {
    set.seed(42)
    z <- adonis2(as.dist(bray[s$sample_id, s$sample_id]) ~ kit, data = as.data.frame(s),
                 permutations = permute::how(blocks = factor(s$fragment), nperm = 9999))
    res[, `:=`(R2 = z$R2[1], p = z$`Pr(>F)`[1])]
  }
  res
}))))
pw[, p_adj := p.adjust(p, method = "BH")]
print(pw[, .(host, kit1, kit2, n1, n2, R2 = round(R2, 2), p, p_adj = round(p_adj, 3))])
pw[, `:=`(kit1 = factor(kit1, levels = kit_order), kit2 = factor(kit2, levels = kit_order),
          host = factor(host, levels = host_order),
          lab = ifelse(is.na(R2), paste0("n=", n1, "/", n2, "\nn.t."),
                       paste0(sprintf("%.2f", R2),
                              fcase(p_adj < 0.001, "***", p_adj < 0.01, "**",
                                    p_adj < 0.05, "*", default = ""),
                              "\nn=", n1, "/", n2)))]
p_f <- ggplot(pw, aes(kit2, kit1, fill = R2)) +
  geom_tile(color = "white") +
  geom_text(aes(label = lab), size = 2.1, lineheight = 0.9) +
  facet_wrap(~ host, nrow = 1) +
  scale_fill_gradient(low = "#F2F7FB", high = "#2C5F8A", na.value = "grey92",
                      limits = c(0, NA), name = expression(R^2)) +
  scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE, limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_r() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                    axis.line = element_blank(), axis.ticks = element_blank(),
                    legend.position = "right")
save_plot(p_f, "f_pairwise_permanova_heatmap", 10, 3)

# ======================================================================
# Figure 4 print panels (8.5 in wide, no text below 6 pt); assembled by
# scripts/build_figures.R as B (pairwise PERMANOVA), E (abundance class), F (UpSet).
# ======================================================================
cat("\nFigure 4 print panels\n")
save_print <- function(p, name, w, h) {
  ggsave(file.path("plots", paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path("plots", paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  cat("  Saved:", name, "\n")
}
theme_fig4 <- function() {
  theme_classic(base_size = 8) +
    theme(strip.background = element_rect(fill = "white", color = "black"),
          strip.text = element_text(face = "bold", size = 6.3),
          axis.text = element_text(size = 6.5))
}

# B: pairwise PERMANOVA. Rows/columns drop the empty MolYsis column and
# PowerSoil row of the 4 x 4 triangle.
pw4 <- copy(pw)
pw4[, `:=`(kit1 = factor(kit1, levels = kit_order[1:3]),
           kit2 = factor(kit2, levels = kit_order[2:4]),
           lab4 = ifelse(is.na(R2), "n.t.",
                         paste0(sprintf("%.2f", R2),
                                fcase(p_adj < 0.001, "***", p_adj < 0.01, "**",
                                      p_adj < 0.05, "*", default = ""))))]
p4b <- ggplot(pw4, aes(kit2, kit1, fill = R2)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = lab4, color = !is.na(R2) & R2 > 0.4), size = 6.5 / .pt) +
  facet_wrap(~ host, nrow = 1) +
  scale_fill_gradient(low = "#F2F7FB", high = "#2C5F8A", na.value = "grey92",
                      limits = c(0, max(pw4$R2, na.rm = TRUE)),
                      name = "Pairwise kit R²") +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_fig4() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", legend.key.height = unit(0.2, "cm"),
        legend.key.width = unit(0.8, "cm"), legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = 6.5), legend.text = element_text(size = 6))
save_print(p4b, "fig4b_pairwise_permanova", 8.5, 2.3)

# F: taxa by kit within each host. All four kit rows in every panel so rows
# line up across hosts; kit names only on the first panel.
upset_print <- function(m, title, show_sets, max_bars = 10, y_lab = "Taxa") {
  sets <- kit_order
  sub <- as.data.frame(m[, sets, drop = FALSE])
  combos <- aggregate(rep(1, nrow(sub)), by = as.list(sub), FUN = sum)
  names(combos)[ncol(combos)] <- "size"
  combos <- combos[rowSums(combos[, sets, drop = FALSE]) > 0, ]
  combos <- head(combos[order(-combos$size), ], max_bars)
  combos$id <- seq_len(nrow(combos))
  dots <- do.call(rbind, lapply(seq_len(nrow(combos)), function(i)
    data.frame(id = combos$id[i], set = sets, member = unlist(combos[i, sets]))))
  dots$set_y <- match(dots$set, rev(sets))
  on <- dots[dots$member == 1, ]
  segs <- do.call(rbind, lapply(split(on, on$id), function(d)
    data.frame(id = d$id[1], ymin = min(d$set_y), ymax = max(d$set_y))))
  x_lim <- c(0.4, max_bars + 0.6)
  p_bar <- ggplot(combos, aes(id, size)) +
    geom_col(fill = "grey30", width = 0.65) +
    geom_text(aes(label = size), vjust = -0.3, size = 6 / .pt) +
    scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    facet_wrap(~ "panel", labeller = as_labeller(setNames(title, "panel"))) +
    labs(x = NULL, y = if (show_sets) y_lab else NULL) +
    theme_fig4() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank())
  p_dots <- ggplot() +
    geom_segment(data = segs, aes(x = id, xend = id, y = ymin, yend = ymax),
                 linewidth = 0.5, color = "grey30") +
    geom_point(data = dots[dots$member == 0, ], aes(id, set_y), size = 1.2,
               color = "grey85") +
    geom_point(data = on, aes(id, set_y), size = 1.2, color = "grey20") +
    scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(sets),
                       labels = if (show_sets) rev(sets) else NULL,
                       limits = c(0.5, length(sets) + 0.5)) +
    labs(x = NULL, y = NULL) +
    theme_fig4() +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(),
          axis.line = element_blank())
  p_bar / p_dots + plot_layout(heights = c(1.6, 1))
}
up4 <- lapply(host_order, function(h) {
  d <- det[host == h]
  upset_print(kit_matrix(d$Reference, d$kit), h, show_sets = h == host_order[1])
})
p4e <- wrap_plots(up4, nrow = 1) & theme(plot.margin = margin(2, 3, 2, 3),
                                         strip.text = element_text(face = "bold", size = 6))
save_print(p4e, "fig4d_upset", 8.5, 2.6)

# E: taxa per sample by abundance class; styled like Figure 4 C/D (kit-coloured
# violins, black points, median bar), kits side by side within each class.
p4f <- ggplot(ab, aes(kit, n, fill = kit)) +
  geom_violin(alpha = 0.2, color = NA, scale = "width") +
  geom_quasirandom(size = 0.9, alpha = 0.6, color = "black", width = 0.3) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.6,
               color = "black") +
  facet_wrap(~ ab_class, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = kit_fill, guide = "none") +
  labs(x = NULL, y = "Taxa per sample") +
  theme_fig4() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3))
save_print(p4f, "fig4e_abundance_class", 8.5, 2.2)

# Supplementary assembly figure, last panel: dereplicated MAG clusters by kit.
p_mag <- upset_print(mag_m, "Dereplicated MAG clusters by extraction kit",
                     show_sets = TRUE, max_bars = nrow(unique(mag_m)),
                     y_lab = "MAG clusters") &
  theme(strip.text = element_text(face = "bold", size = 7))
save_print(p_mag, "supp7e_mag_cluster_upset", 10, 2.4)

cat("\nDone. Plots in", out_dir, "\n")
