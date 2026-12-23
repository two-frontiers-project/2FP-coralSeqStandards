# Dereplicated MAG clusters and the ones excluded as non-bacterial.
# A cluster is excluded when GTDB-Tk could not classify its representative
# ("Unclassified": no or too few bacterial/archaeal marker genes) even though
# CheckM scored the bins medium/high quality; these bins are host-derived.
# Every analysis that counts MAGs uses mag_cluster_table() and keeps only
# rows with bacterial == TRUE.
mag_cluster_table <- function(data_dir = "data_packet") {
  g <- data.table::rbindlist(list(
    data.table::fread(file.path(data_dir, "mags", "gtdbtk.bac120.summary.tsv")),
    data.table::fread(file.path(data_dir, "mags", "gtdbtk.ar53.summary.tsv"))), fill = TRUE)
  derep <- data.table::fread(file.path(data_dir, "mags", "dereplication", "map_input_to_reps.tsv"),
                             header = FALSE, col.names = c("input_mag", "representative",
                                                           "dist_to_rep", "next_rep", "dist_next"))
  stopifnot(!anyDuplicated(g$user_genome), !anyDuplicated(derep$input_mag),
            setequal(unique(derep$representative), g$user_genome))
  g[, bacterial := !startsWith(classification, "Unclassified")]
  out <- merge(derep[, .(input_mag, representative)],
               g[, .(representative = user_genome, classification, bacterial,
                     gtdbtk_warnings = warnings)], by = "representative")
  stopifnot(nrow(out) == nrow(derep))
  out[]
}
