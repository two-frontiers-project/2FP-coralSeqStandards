#!/usr/bin/env Rscript
# ============================================================
# Sensitivity of the main conclusions to contaminant removal.
#
# Contaminants are removed in two steps (scripts/run_decontam.R): prevalence-based
# decontam against the extraction blanks, and a manually curated genus list built
# from the literature. The concern is that manual curation calls taxa contaminants
# largely on prior ecological association, which is uncertain in both directions.
# This script separates high-confidence from uncertain curation calls and reports
# how much of the data each step removes and whether the conclusions change.
#
# Scenarios (all on the baseline shotgun table):
#   none                     no contaminant removal at all
#   decontam only            prevalence decontam against the blanks, no curation
#   decontam + high-conf     adds only curated genera annotated confidence = high
#                            (plus the four human-skin genera removed by rule)
#   decontam + full curation the published analysis
#
# Reported per scenario: bacterial reads removed overall and per kit, the kit
# ranking by mean bacterial reads, per-host kit PERMANOVA R-squared, and median
# richness per kit. The decontam flags are recomputed here and checked against
# bacteria_merged_decontam.csv, so this script cannot drift from run_decontam.R.
#
# Run from project root:  Rscript scripts/decontam_sensitivity.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(decontam)
  library(vegan)
})

data_dir <- "data_packet"
out_dir <- file.path(data_dir, "decontam")
source("scripts/config.R")   # JACCARD_OPTIMAL_CUTOFF, MIN_COV_THRESHOLD
PREV_CUTOFF <- MIN_COV_THRESHOLD

kit_short_map <- c("MolYsis Microbiome Kit" = "MolYsis",
                   "QIAGEN AllPrep Micro DNA Kit" = "AllPrep",
                   "QIAGEN Blood & Tissue DNA Kit" = "Blood&Tissue",
                   "QIAGEN PowerSoil DNA Kit" = "PowerSoil")
kit_order <- unname(kit_short_map)
host_order <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
                "Pocillopora favosa", "Sclerophytum leptoclados")

source("scripts/read_sample_metadata.R")
meta <- as.data.table(read_sample_metadata(design = TRUE))
meta[, `:=`(kit = factor(unname(kit_short_map[kit_full]), levels = kit_order),
            host = factor(species, levels = host_order))]

# ============================================================
# Removal sets, recomputed exactly as scripts/run_decontam.R does
# ============================================================
curation <- fread(file.path(out_dir, "shotgun_removed_contaminant_rows_annotated.csv"),
                  select = c("genus", "recommendation", "evidence_class", "confidence"),
                  showProgress = FALSE)
curation[, genus := str_remove(genus, "^g__")]
curation <- curation[, .(recommendation = if ("retain" %in% recommendation) "retain" else recommendation[1],
                         evidence_class = evidence_class[1], confidence = confidence[1]),
                     by = genus]
always_remove <- c("Cutibacterium", "Corynebacterium", "Kocuria", "Micrococcus")
curated_genera <- union(setdiff(curation[recommendation == "drop", genus], "Lactococcus"),
                        always_remove)
protected_extra <- fread(file.path(out_dir, "protected_genera.csv"))
protected_genera <- union(curation[recommendation == "retain", genus], protected_extra$genus)
curated_genera <- setdiff(curated_genera, protected_genera)
# High-confidence subset of the curated list; the four human-skin genera are
# removed by rule and count as high confidence.
high_conf_genera <- union(
  intersect(curated_genera, curation[recommendation == "drop" & confidence == "high", genus]),
  intersect(curated_genera, always_remove))
cat("Manually curated genera removed:", length(curated_genera),
    "| high confidence:", length(high_conf_genera),
    "| medium/low:", length(setdiff(curated_genera, high_conf_genera)), "\n")
cat("Protected genera (never removed):", length(protected_genera), "\n\n")

curated_species_rx <- regex(paste(c("Klebsiella\\s+pneumoniae", "Lactobacillus\\s+crispatus",
                                    "Lactococcus\\s+lactis"), collapse = "|"), ignore_case = TRUE)

# ---- Raw table and decontam flags ------------------------------------------
bac <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged.csv.gz"),
             showProgress = FALSE)
bac[, genus_clean := str_remove(genus, "^g__")]
bac[genus_clean == "" | is.na(genus_clean), genus_clean := "Unclassified"]
bac[, species_clean := str_remove(species, "^s__")]
bac[species_clean == "" | is.na(species_clean), species_clean := "Unclassified"]
bac[, sample_id := sub("^filtered_", "", sub("\\.cov$", "", sample))]
bac[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]

real <- bac[dataset == "baseline_bac_taxonomy_covs" & loccode %in% meta$loccode]
neg <- bac[dataset == "control_bac_taxonomy_covs"]
all_shot <- rbind(real, neg)

species_counts <- all_shot[, .(reads = sum(Num_reads_est, na.rm = TRUE)),
                           by = .(sample_id, species_clean)]
species_wide <- dcast(species_counts, sample_id ~ species_clean, value.var = "reads", fill = 0)
species_mat_counts <- as.matrix(species_wide[, -1, with = FALSE])
rownames(species_mat_counts) <- species_wide$sample_id
species_mat <- sweep(species_mat_counts, 1, rowSums(species_mat_counts), "/")
species_mat[!is.finite(species_mat)] <- 0
protected_species <- unique(all_shot[genus_clean %in% protected_genera, species_clean])
res <- isContaminant(species_mat, method = "prevalence",
                     neg = rownames(species_mat) %in% neg$sample_id, threshold = 0.25)
flagged_species <- setdiff(rownames(res)[which(res$contaminant)],
                           c("Unclassified", protected_species))
cat("decontam-flagged species:", length(flagged_species), "\n")

base <- bac[dataset == "baseline_bac_taxonomy_covs"]
base[, `:=`(
  is_decontam = species_clean %chin% flagged_species,
  is_curated_full = genus_clean %chin% curated_genera |
    str_detect(str_remove(species, "^s__"), curated_species_rx),
  is_curated_high = genus_clean %chin% high_conf_genera |
    str_detect(str_remove(species, "^s__"), curated_species_rx))]
for (col in c("is_curated_full", "is_curated_high"))
  set(base, which(is.na(base[[col]])), col, FALSE)

# ---- Check the reconstruction against the published table -------------------
published <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv"),
                   select = c("sample", "dataset", "Reference"), showProgress = FALSE)
published <- published[dataset == "baseline_bac_taxonomy_covs"]
mine <- base[!(is_decontam | is_curated_full), .(sample, Reference)]
if (nrow(mine) != nrow(published) ||
    !identical(sort(paste(mine$sample, mine$Reference)),
               sort(paste(published$sample, published$Reference))))
  stop("Recomputed removal set does not reproduce bacteria_merged_decontam.csv; ",
       "run_decontam.R and this script have diverged (", nrow(mine), " vs ",
       nrow(published), " retained rows)")
cat("Reconstruction reproduces bacteria_merged_decontam.csv exactly.\n\n")

# ============================================================
# Scenarios
# ============================================================
scenarios <- list(
  "none"                     = quote(rep(FALSE, nrow(base))),
  "decontam only"            = quote(is_decontam),
  "decontam + high-conf"     = quote(is_decontam | is_curated_high),
  "decontam + full curation" = quote(is_decontam | is_curated_full))

base <- merge(base, meta[, .(loccode, kit, host)], by = "loccode")

# ---- Reads removed ---------------------------------------------------------
total_reads <- base[, sum(Num_reads_est, na.rm = TRUE)]
per_sample_total <- base[, .(total = sum(Num_reads_est, na.rm = TRUE)), by = .(sample_id, kit, host)]

reads_tbl <- rbindlist(lapply(names(scenarios), function(s) {
  rm_flag <- base[, eval(scenarios[[s]])]
  removed <- base[rm_flag, .(removed = sum(Num_reads_est, na.rm = TRUE)), by = sample_id]
  d <- merge(per_sample_total, removed, by = "sample_id", all.x = TRUE)
  d[is.na(removed), removed := 0]
  d[, pct := 100 * removed / total]
  data.table(scenario = s,
             pct_reads_removed_overall = 100 * sum(d$removed) / sum(d$total),
             mean_pct_removed_per_sample = mean(d$pct),
             median_pct_removed_per_sample = median(d$pct),
             mean_bacterial_reads_retained = mean(d$total - d$removed))
}))
cat("=== Bacterial reads removed by contaminant filtering ===\n")
print(reads_tbl[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

cat("\n=== Mean bacterial reads retained per sample, by kit ===\n")
kit_reads <- rbindlist(lapply(names(scenarios), function(s) {
  rm_flag <- base[, eval(scenarios[[s]])]
  d <- base[!rm_flag, .(reads = sum(Num_reads_est, na.rm = TRUE)), by = .(sample_id, kit)]
  d <- merge(unique(per_sample_total[, .(sample_id, kit)]), d, by = c("sample_id", "kit"), all.x = TRUE)
  d[is.na(reads), reads := 0]
  d[, .(scenario = s, mean_reads = mean(reads)), by = kit]
}))
kit_reads[, rank := frank(-mean_reads), by = scenario]
print(dcast(kit_reads, scenario ~ kit, value.var = "mean_reads")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x) else x)])
cat("\nKit ranking by mean bacterial reads (1 = most):\n")
print(dcast(kit_reads, scenario ~ kit, value.var = "rank"))
cat("\nPer-kit share of reads removed by the manual step alone (full - decontam only):\n")
mc <- merge(kit_reads[scenario == "decontam only", .(kit, decontam_only = mean_reads)],
            kit_reads[scenario == "decontam + full curation", .(kit, full = mean_reads)], by = "kit")
mc[, pct_further_removed := round(100 * (decontam_only - full) / decontam_only, 1)]
print(mc[, .(kit, decontam_only = round(decontam_only), full = round(full), pct_further_removed)])

# ============================================================
# Does the kit effect survive each scenario?
# ============================================================
# Same design as Figure 4A: one library per extract, fragment-unknown libraries
# excluded, fragments with >= 2 kits, kit permuted within fragment.
cat("\n=== Per-host kit PERMANOVA R-squared under each scenario (Figure 4A design) ===\n")
set.seed(42)
perm_tbl <- rbindlist(lapply(names(scenarios), function(s) {
  rm_flag <- base[, eval(scenarios[[s]])]
  keep <- base[!rm_flag]
  prev <- keep[min_cov > PREV_CUTOFF, .(n = uniqueN(sample_id)), by = species_clean]
  det <- keep[species_clean %chin% prev[n >= MIN_TAXA_SAMPLE_PREVALENCE, species_clean] &
                min_cov > JACCARD_OPTIMAL_CUTOFF]
  w <- dcast(det[, .(Reference, sample_id, Coverage_est)], sample_id ~ Reference,
             value.var = "Coverage_est", fill = 0)
  m <- as.matrix(w[, -1]); rownames(m) <- w$sample_id
  m <- m[rowSums(m) > 0, , drop = FALSE]
  a <- unique(det[sample_id %chin% rownames(m), .(sample_id, kit, host)])[match(rownames(m), sample_id)]
  a[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]
  a <- merge(a, meta[, .(loccode, fragment, fragment_unknown)], by = "loccode", sort = FALSE)
  stopifnot(nrow(a) == nrow(m))
  dm <- as.matrix(vegdist(decostand(m, method = "hellinger"), method = "bray"))
  rbindlist(lapply(host_order, function(h) {
    ah <- a[host == h & !(fragment_unknown) & !is_repeat_library(sample_id)]
    ah <- ah[fragment %in% ah[, uniqueN(kit), by = fragment][V1 >= 2, fragment]]
    stopifnot(nrow(ah) >= 4, uniqueN(ah$kit) >= 2)
    set.seed(42)  # as in Figure 4A, so p-values match
    z <- adonis2(as.dist(dm[ah$sample_id, ah$sample_id]) ~ kit, data = as.data.frame(ah),
                 permutations = permute::how(blocks = factor(ah$fragment), nperm = 9999))
    data.table(scenario = s, host = h, n = nrow(ah), R2 = z$R2[1], p = z$`Pr(>F)`[1])
  }))
}))
print(dcast(perm_tbl, scenario ~ host, value.var = "R2")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\nLargest kit PERMANOVA p-value across scenarios and hosts:", max(perm_tbl$p), "\n")

# ---- Median richness per kit ------------------------------------------------
cat("\n=== Median bacterial richness per sample, by kit ===\n")
rich_tbl <- rbindlist(lapply(names(scenarios), function(s) {
  rm_flag <- base[, eval(scenarios[[s]])]
  keep <- base[!rm_flag]
  prev <- keep[min_cov > PREV_CUTOFF, .(n = uniqueN(sample_id)), by = species_clean]
  det <- keep[species_clean %chin% prev[n >= MIN_TAXA_SAMPLE_PREVALENCE, species_clean] &
                min_cov > JACCARD_OPTIMAL_CUTOFF]
  r <- det[, .(richness = uniqueN(Reference)), by = .(sample_id, kit)]
  r <- merge(unique(per_sample_total[, .(sample_id, kit)]), r, by = c("sample_id", "kit"), all.x = TRUE)
  r[is.na(richness), richness := 0]
  r[, .(scenario = s, median_richness = as.numeric(median(richness))), by = kit]
}))
print(dcast(rich_tbl, scenario ~ kit, value.var = "median_richness"))

# ---- Tidy summary for Supplementary Table 2 --------------------------------
# scripts/build_abundance_workbook.R reads this into the "S2 curation
# sensitivity" tab.
summary_tbl <- rbindlist(list(
  reads_tbl[, .(section = "Bacterial reads removed", scenario, group = "All samples",
                metric = "% of bacterial reads removed", value = pct_reads_removed_overall)],
  reads_tbl[, .(section = "Bacterial reads removed", scenario, group = "All samples",
                metric = "Mean % removed per sample", value = mean_pct_removed_per_sample)],
  reads_tbl[, .(section = "Bacterial reads removed", scenario, group = "All samples",
                metric = "Median % removed per sample", value = median_pct_removed_per_sample)],
  kit_reads[, .(section = "Bacterial reads retained", scenario, group = as.character(kit),
                metric = "Mean bacterial reads per sample", value = mean_reads)],
  kit_reads[, .(section = "Bacterial reads retained", scenario, group = as.character(kit),
                metric = "Rank among kits (1 = most)", value = as.numeric(rank))],
  perm_tbl[, .(section = "Kit effect (PERMANOVA)", scenario, group = host,
               metric = "Kit R2", value = R2)],
  perm_tbl[, .(section = "Kit effect (PERMANOVA)", scenario, group = host,
               metric = "p", value = p)],
  rich_tbl[, .(section = "Bacterial richness", scenario, group = as.character(kit),
               metric = "Median richness per sample", value = median_richness)]))
curated_counts <- data.table(
  section = "Manual curation list", scenario = "decontam + full curation",
  group = c("All curated genera", "High confidence", "Medium or low confidence",
            "Protected genera"),
  metric = "Number of genera",
  value = c(length(curated_genera), length(high_conf_genera),
            length(setdiff(curated_genera, high_conf_genera)), length(protected_genera)))
summary_tbl <- rbind(summary_tbl, curated_counts)
summary_tbl[, value := round(value, 4)]
sens_out <- file.path(out_dir, "decontam_sensitivity_summary.csv")
fwrite(summary_tbl, sens_out)
cat("\nSaved:", sens_out, "(", nrow(summary_tbl), "rows )\n")

cat("\nDone. Scenario order in every table: none -> decontam only -> ",
    "decontam + high-confidence curation -> decontam + full curation (published).\n")
