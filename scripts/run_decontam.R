#!/usr/bin/env Rscript
# ============================================================
# Contaminant removal for the shotgun (xtree) and 16S data.
#
# This is the ONLY place contaminants are defined and removed. Every figure
# script reads the decontaminated tables written here; none of them keep their
# own contaminant lists.
#
# Removal list, per data type:
#   manual curation: genera the literature-based annotation marks "drop" (plus
#     Cutibacterium, Corynebacterium, Kocuria, Micrococcus), applied to both datasets
#   + decontam::isContaminant(method = "prevalence", threshold = 0.25) calls
#     from that data type's own negative controls, run on species-level
#     relative-abundance matrices for shotgun data.
#   Shotgun negatives: dataset "control_bac_taxonomy_covs" (3 extraction blanks).
#     Species flagged by prevalence are removed at the species level; the
#     manually curated exclusion list is applied at the genus level.
#   16S negatives:     PCRneg1, PCRneg2. The positive control (Pos) is dropped.
#     16S decontam runs at every rank (phylum .. genus); a row is removed if its
#     taxon is flagged at any rank.
#   Genera in protected_genera (annotation "retain") are never removed.
#
# Rows are not otherwise filtered by coverage here; that is applied in the figures.
#
# Outputs:
#   data_packet/decontam/contaminant_removal_list.csv (review: taxon, reason, evidence)
#   data_packet/decontam/16S_contaminant_removals.xlsx (16S removals, fully annotated)
#   data_packet/decontam/shotgun_removed_contaminant_rows.csv (removed rows + source)
#   data_packet/alignment/xtree_r232_2026/bacteria_merged_decontam.csv
#   data_packet/16S/gtdb_r232_reps_clean/genus_abundance_table_decontam.tsv
#
# Run from project root: Rscript scripts/run_decontam.R
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(decontam)
})

data_dir <- "data_packet"
out_dir <- file.path(data_dir, "decontam")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Manual curation: literature-based annotation, one recommendation per genus ----
# data_packet/decontam/shotgun_removed_contaminant_rows_annotated.csv (manual curation;
# recommendation drop / uncertain / retain, with evidence and citation).
#   drop                -> removed from shotgun and 16S (manual curation)
#   retain              -> protected: never removed, even if decontam flags it
#   uncertain           -> removed only if decontam flags it, except the human
#                          skin genera below, which are always removed
curation <- fread(file.path(out_dir, "shotgun_removed_contaminant_rows_annotated.csv"),
                  select = c("genus", "recommendation", "evidence_class", "confidence",
                             "rationale", "specific_reference"), showProgress = FALSE)
curation[, genus := str_remove(genus, "^g__")]
curation <- curation[, .(recommendation = if ("retain" %in% recommendation) "retain" else recommendation[1],
                         evidence_class = evidence_class[1], confidence = confidence[1],
                         rationale = rationale[1], specific_reference = specific_reference[1]),
                     by = genus]
always_remove <- c("Cutibacterium", "Corynebacterium", "Kocuria", "Micrococcus")
# Lactococcus was annotated only via the L. lactis species rule below; not removed as a genus.
curated_genera <- union(setdiff(curation[recommendation == "drop", genus], "Lactococcus"),
                        always_remove)

# ---- Genera never removed ----
# Annotation "retain" genera plus data_packet/decontam/protected_genera.csv
# (marine, coral- and sponge-associated genera, and Actinomyces), each with a reason.
protected_extra <- fread(file.path(out_dir, "protected_genera.csv"))
stopifnot(!anyDuplicated(protected_extra$genus), !anyNA(protected_extra$reason))
protected_genera <- union(curation[recommendation == "retain", genus], protected_extra$genus)
unprotected_curated <- intersect(curated_genera, protected_genera)
if (length(unprotected_curated))
  cat("  Protected genera taken off the manual removal list:", paste(unprotected_curated, collapse = ", "), "\n")
curated_genera <- setdiff(curated_genera, protected_genera)

# One reference link per manually curated genus (removed or kept); editable.
references <- fread(file.path(out_dir, "manual_curation_references.csv"))
DECONTAM_REF <- "https://doi.org/10.1186/s40168-018-0605-2"  # Davis et al. 2018, decontam
missing_ref <- setdiff(c(curated_genera, protected_genera), references$genus)
if (length(missing_ref)) stop("No reference for: ", paste(missing_ref, collapse = ", "))

# Short plain-language reason for each decision.
short_reason <- function(genus, decontam) {
  ev <- curation$evidence_class[match(genus, curation$genus)]
  fcase(genus %in% protected_extra$genus, protected_extra$reason[match(genus, protected_extra$genus)],
        genus %in% protected_genera, "Coral-associated",
        genus %in% always_remove, "Human skin contaminant",
        decontam, "More prevalent in negative controls than in samples",
        ev == "human contaminant", "Human-associated contaminant",
        ev == "kitome reagent contaminant", "Laboratory reagent contaminant",
        ev == "environmental non-coral", "Environmental, not coral-associated",
        default = NA_character_)
}

# Species-level curated contaminants (shotgun only; the 16S table is genus level).
curated_species_rx <- regex(paste(c("Klebsiella\\s+pneumoniae",
                                    "Lactobacillus\\s+crispatus",
                                    "Lactococcus\\s+lactis"), collapse = "|"),
                            ignore_case = TRUE)

run_prevalence_decontam <- function(mat, is_neg) {
  res <- isContaminant(mat, method = "prevalence", neg = is_neg, threshold = 0.25)
  rownames(res)[which(res$contaminant)]
}
# Percent of negative controls and of real samples in which each genus is present,
# and its reads in real samples, for the review table.
genus_prevalence <- function(mat, is_neg) {
  data.table(genus = colnames(mat),
             pct_negative_controls = round(100 * colMeans(mat[is_neg, , drop = FALSE] > 0), 1),
             pct_samples = round(100 * colMeans(mat[!is_neg, , drop = FALSE] > 0), 1),
             reads_in_samples = colSums(mat[!is_neg, , drop = FALSE]))
}

# ============================================================
# SHOTGUN
# ============================================================
cat("Shotgun: loading bacteria_merged.csv ...\n")
source("scripts/read_sample_metadata.R")
meta <- data.table::as.data.table(read_sample_metadata())
bac <- fread(file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged.csv.gz"),
             showProgress = FALSE)

bac[, genus_clean := str_remove(genus, "^g__")]
bac[genus_clean == "" | is.na(genus_clean), genus_clean := "Unclassified"]

bac[, sample_id := sub("^filtered_", "", sub("\\.cov$", "", sample))]
bac[, loccode := str_extract(sample_id, "(?<=_)[A-Z][0-9]+[A-D](?=_)")]
bac[, species_clean := str_remove(species, "^s__")]
bac[species_clean == "" | is.na(species_clean), species_clean := "Unclassified"]
real <- bac[dataset == "baseline_bac_taxonomy_covs" & loccode %in% meta$loccode]
neg  <- bac[dataset == "control_bac_taxonomy_covs"]
cat("  Real (baseline) samples:", uniqueN(real$sample_id),
    "| negative controls:", uniqueN(neg$sample_id), "\n")

all_shot <- rbind(real, neg)

# Run prevalence decontam on species-level relative abundances. The manual
# curation list remains genus-level and is applied separately below.
species_counts <- all_shot[, .(reads = sum(Num_reads_est, na.rm = TRUE)),
                           by = .(sample_id, species_clean)]
species_wide <- dcast(species_counts, sample_id ~ species_clean,
                      value.var = "reads", fill = 0)
species_mat_counts <- as.matrix(species_wide[, -1, with = FALSE])
rownames(species_mat_counts) <- species_wide$sample_id
species_totals <- rowSums(species_mat_counts)
species_mat <- sweep(species_mat_counts, 1, species_totals, "/")
species_mat[!is.finite(species_mat)] <- 0
protected_species <- unique(all_shot[genus_clean %in% protected_genera, species_clean])
shot_flagged_species <- setdiff(
  run_prevalence_decontam(species_mat, rownames(species_mat) %in% neg$sample_id),
  c("Unclassified", protected_species)
)
shot_flagged_genera <- unique(all_shot[species_clean %in% shot_flagged_species, genus_clean])
shot_flagged_genera <- setdiff(shot_flagged_genera, "Unclassified")

# Genus-level prevalence is retained only for the review table and diagnostics.
genus_counts <- all_shot[, .(reads = sum(Num_reads_est, na.rm = TRUE)),
                         by = .(sample_id, genus_clean)]
genus_wide <- dcast(genus_counts, sample_id ~ genus_clean,
                    value.var = "reads", fill = 0)
genus_mat <- as.matrix(genus_wide[, -1, with = FALSE])
rownames(genus_mat) <- genus_wide$sample_id

shot_prev <- genus_prevalence(genus_mat, rownames(genus_mat) %in% neg$sample_id)

# A row is removed if its genus or species is manually curated, or its species is
# flagged by decontam. Rows with no species name cannot match a curated species.
is_curated_genus <- bac$genus_clean %in% curated_genera
is_curated_species <- str_detect(bac$species_clean, curated_species_rx)
is_curated <- is_curated_genus | is_curated_species
is_decontam <- bac$species_clean %in% shot_flagged_species
is_contam <- is_curated | is_decontam
stopifnot(!anyNA(is_contam))
base_rows <- bac$dataset == "baseline_bac_taxonomy_covs"
cat("  decontam-flagged species:", length(shot_flagged_species), "( in",
    length(shot_flagged_genera), "genera ) | curated genera:", length(curated_genera), "\n")

# Each removed row is listed under exactly one entry of the review table:
# curated genus, else curated species, else the decontam-flagged species.
bac[, rm_taxon := fcase(is_curated_genus, genus_clean,
                        is_curated_species, species_clean,
                        is_decontam, species_clean, default = NA_character_)]
bac[, rm_rank := fcase(is_curated_genus, "genus", is_contam, "species", default = NA_character_)]
bac[, rm_method := fcase(is_curated, "Manual curation", is_decontam, "decontam", default = NA_character_)]
stopifnot(identical(!is.na(bac$rm_taxon), is_contam))
real_ids <- unique(real$sample_id); neg_ids <- unique(neg$sample_id)
# Reads and prevalence of the rows actually removed, per entry.
shot_removed_tab <- bac[is_contam & sample_id %in% c(real_ids, neg_ids) & Num_reads_est > 0,
  .(pct_negative_controls = round(100 * uniqueN(sample_id[sample_id %in% neg_ids]) / length(neg_ids), 1),
    pct_samples = round(100 * uniqueN(sample_id[sample_id %in% real_ids]) / length(real_ids), 1),
    reads_in_samples = sum(Num_reads_est[sample_id %in% real_ids])),
  by = .(taxon = rm_taxon, rank = rm_rank, method = rm_method)][reads_in_samples > 0]
stopifnot(!anyDuplicated(shot_removed_tab$taxon))
cat("  Shotgun removal entries with reads in samples:", nrow(shot_removed_tab),
    "| reads removed from samples:", sum(shot_removed_tab$reads_in_samples), "\n")

# All removed baseline rows with their source, for the supplementary contaminant
# heatmap. Source priority: curated > decontam.
removed <- bac[is_contam & base_rows, .(sample, Reference, phylum, genus, species, min_cov, Coverage_est)]
removed[, source := fifelse(is_curated[is_contam & base_rows], "curated", "decontam")]
fwrite(removed, file.path(out_dir, "shotgun_removed_contaminant_rows.csv"))

clean <- bac[!is_contam & dataset != "control_bac_taxonomy_covs"]
clean[, c("genus_clean", "species_clean", "sample_id", "loccode",
          "rm_taxon", "rm_rank", "rm_method") := NULL]
shot_out <- file.path(data_dir, "alignment", "xtree_r232_2026", "bacteria_merged_decontam.csv")
fwrite(clean, shot_out)
cat("  Saved:", shot_out, "\n")
rm(bac, real, neg, clean); invisible(gc())

# ============================================================
# 16S
# ============================================================
cat("16S: loading genus_abundance_table.tsv ...\n")
tab_dir <- file.path(data_dir, "16S", "gtdb_r232_reps_clean")
amp <- fread(file.path(tab_dir, "genus_abundance_table.tsv"))
neg_16s <- c("PCRneg1", "PCRneg2")
drop_16s <- "Pos"
sample_cols <- setdiff(names(amp), c("taxon", drop_16s))
stopifnot(all(neg_16s %in% sample_cols))

# decontam is run separately at every rank (phylum .. genus): counts are
# collapsed to each rank's lineage prefix, and a row is removed if its taxon is
# flagged at ANY rank. This also covers rows with no genus assigned. Rows whose
# genus is in protected_genera are never removed by decontam.
ranks16 <- c(phylum = "p", class = "c", order = "o", family = "f", genus = "g")
real16 <- setdiff(sample_cols, neg_16s)
lineage_to <- function(taxon, prefix) {  # lineage truncated at a rank; NA if unassigned
  parts <- str_split(taxon, ";")
  vapply(parts, function(p) {
    i <- which(str_detect(p, paste0("^\\s*", prefix, "__.+")))
    if (length(i)) paste(p[seq_len(i[1])], collapse = ";") else NA_character_
  }, character(1))
}
amp[, genus_name := str_trim(str_match(taxon, "(?:^|;)\\s*g__([^;]+)")[, 2])]
counts16 <- as.matrix(amp[, ..sample_cols])
is_protected_row <- !is.na(amp$genus_name) & amp$genus_name %in% protected_genera
rank_flag <- rep(FALSE, nrow(amp))
row_flag_key <- list()  # per rank: the flagged lineage each row falls in, or NA
flag_rows <- list()
for (r in names(ranks16)) {
  key <- lineage_to(amp$taxon, ranks16[[r]])
  ok <- !is.na(key)
  mat_r <- t(rowsum(counts16[ok, , drop = FALSE], key[ok]))
  is_neg <- rownames(mat_r) %in% neg_16s
  flagged <- run_prevalence_decontam(mat_r, is_neg)
  # A flag counts only if the taxon is still in a negative control without its
  # protected genera; otherwise the flag came from a protected genus.
  in_neg_unprotected <- vapply(flagged, function(k)
    sum(counts16[ok & key == k & !is_protected_row, neg_16s, drop = FALSE]) > 0, logical(1))
  flagged <- flagged[in_neg_unprotected]
  prev <- genus_prevalence(mat_r, is_neg)[genus %in% flagged]
  if (nrow(prev))
    flag_rows[[r]] <- prev[, .(rank = r, lineage = genus,
                               taxon = str_remove(str_extract(genus, "[^;]+$"), "^\\s*[a-z]__"),
                               pct_negative_controls, pct_samples, reads_in_samples)]
  rank_flag <- rank_flag | (ok & key %in% flagged)
  row_flag_key[[r]] <- fifelse(ok & key %in% flagged, key, NA_character_)
}
rank_flag <- rank_flag & !(amp$genus_name %in% protected_genera)
# No flags at any rank is a valid outcome: keep the columns so later steps work.
flags16 <- rbindlist(c(list(data.table(rank = character(), lineage = character(),
                                       taxon = character(), pct_negative_controls = numeric(),
                                       pct_samples = numeric(), reads_in_samples = numeric())),
                       flag_rows))

is_curated16 <- !is.na(amp$genus_name) & amp$genus_name %in% curated_genera
is_contam16 <- is_curated16 | rank_flag
cat("  decontam flags by rank:",
    paste(names(ranks16), sapply(names(ranks16), function(r) sum(flags16$rank == r)),
          sep = " = ", collapse = "; "), "| curated genera present:",
    uniqueN(amp$genus_name[is_curated16]), "| real-sample reads removed:",
    sprintf("%.2f%%", 100 * sum(counts16[is_contam16, real16]) / sum(counts16[, real16])), "\n")

amp_out <- amp[!is_contam16, c("taxon", real16), with = FALSE]
out16 <- file.path(tab_dir, "genus_abundance_table_decontam.tsv")
fwrite(amp_out, out16, sep = "\t")
cat("  Saved:", out16, "(PCR negatives and positive control removed)\n")

# ============================================================
# Decision list: every removed taxon and every genus kept by manual curation,
# with a short reason and one reference link. 16S is also written as an xlsx.
# ============================================================
genus_mat16 <- t(rowsum(counts16[!is.na(amp$genus_name), , drop = FALSE],
                        amp$genus_name[!is.na(amp$genus_name)]))
prev16_genus <- genus_prevalence(genus_mat16, rownames(genus_mat16) %in% neg_16s)

# Each removed 16S row is listed under exactly one entry: its curated genus, else
# the most specific rank at which decontam flagged its lineage.
flag_key16 <- rep(NA_character_, nrow(amp)); flag_rank16 <- rep(NA_character_, nrow(amp))
for (r in rev(names(ranks16))) {  # genus first, then broader ranks
  k <- row_flag_key[[r]]
  take <- is.na(flag_key16) & !is.na(k) & rank_flag
  flag_key16[take] <- k[take]; flag_rank16[take] <- r
}
stopifnot(identical(!is.na(flag_key16), rank_flag))
removed16 <- data.table(
  taxon_row = amp$taxon,
  taxon = fifelse(is_curated16, amp$genus_name,
                  str_remove(str_extract(flag_key16, "[^;]+$"), "^\\s*[a-z]__")),
  rank = fifelse(is_curated16, "genus", flag_rank16),
  method = fifelse(is_curated16, "Manual curation", "decontam"),
  lineage = fifelse(is_curated16, NA_character_, flag_key16))[is_contam16]
stopifnot(!anyNA(removed16$taxon), !anyNA(removed16$rank))
fwrite(removed16, file.path(out_dir, "16S_removed_rows.csv"))
cat("  Saved: data_packet/decontam/16S_removed_rows.csv (", nrow(removed16), "rows )\n")

cnt_rm16 <- counts16[is_contam16, , drop = FALSE]
removed16_tab <- removed16[, {
  m <- cnt_rm16[.I, , drop = FALSE]
  .(pct_negative_controls = round(100 * mean(colSums(m[, neg_16s, drop = FALSE]) > 0), 1),
    pct_samples = round(100 * mean(colSums(m[, real16, drop = FALSE]) > 0), 1),
    reads_in_samples = sum(m[, real16]))
}, by = .(taxon, rank, method, lineage)][reads_in_samples > 0]
stopifnot(!anyDuplicated(removed16_tab[, .(taxon, rank)]))

# Protected genera: listed as kept, with their prevalence (0 if absent from the data).
kept_rows <- function(prev, data) {
  k <- merge(data.table(genus = protected_genera), prev, by = "genus", all.x = TRUE)
  absent <- is.na(k$reads_in_samples)
  k[absent, `:=`(pct_negative_controls = 0, pct_samples = 0, reads_in_samples = 0)]
  k[, .(data = data, taxon = genus, rank = "genus", action = "Kept", method = "Manual curation",
        pct_negative_controls, pct_samples, reads_in_samples, lineage = NA_character_)]
}
decisions <- rbind(
  shot_removed_tab[, .(data = "shotgun", taxon, rank, action = "Removed", method,
                       pct_negative_controls, pct_samples, reads_in_samples, lineage = NA_character_)],
  kept_rows(shot_prev, "shotgun"),
  removed16_tab[, .(data = "16S", taxon, rank, action = "Removed", method,
                    pct_negative_controls, pct_samples, reads_in_samples, lineage)],
  kept_rows(prev16_genus, "16S"))
stopifnot(!anyNA(decisions[, .(pct_negative_controls, pct_samples, reads_in_samples)]))
# Reason and reference: decontam entries cite decontam; curated entries (genus, or
# species via its genus) cite the curation evidence for that genus.
decisions[, ref_genus := fifelse(rank == "species", word(taxon, 1), taxon)]
decisions[, reason := short_reason(ref_genus, method == "decontam")]
if (anyNA(decisions$reason)) stop("No reason for: ", paste(decisions[is.na(reason), unique(taxon)], collapse = ", "))
decisions[, reference := fifelse(method == "decontam", DECONTAM_REF,
                                 references$reference[match(ref_genus, references$genus)])]
if (anyNA(decisions$reference))
  stop("No reference for: ", paste(decisions[is.na(reference), unique(taxon)], collapse = ", "))
decisions[, ref_genus := NULL]
setorder(decisions, data, -action, method, -reads_in_samples)
fwrite(decisions[, .(data, taxon, rank, action, method, reason, reference,
                     pct_negative_controls, pct_samples, reads_in_samples, lineage)],
       file.path(out_dir, "contaminant_removal_list.csv"))
cat("Saved: data_packet/decontam/contaminant_removal_list.csv (", nrow(decisions), "rows )\n")

rev16 <- decisions[data == "16S", .(Taxon = taxon, Rank = rank, Action = action, Method = method,
                                    Reason = reason, Reference = reference,
                                    `% of negative controls` = pct_negative_controls,
                                    `% of samples` = pct_samples, `Reads in samples` = reads_in_samples)]
class(rev16$Reference) <- "hyperlink"
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "16S")
openxlsx::writeData(wb, "16S", rev16, withFilter = TRUE,
                    headerStyle = openxlsx::createStyle(textDecoration = "bold"))
openxlsx::freezePane(wb, "16S", firstRow = TRUE)
openxlsx::setColWidths(wb, "16S", cols = seq_along(rev16), widths = c(22, 8, 9, 16, 38, 55, 12, 10, 12))
openxlsx::saveWorkbook(wb, file.path(out_dir, "16S_contaminant_removals.xlsx"), overwrite = TRUE)
cat("Saved: data_packet/decontam/16S_contaminant_removals.xlsx (", nrow(rev16), "rows )\n")
