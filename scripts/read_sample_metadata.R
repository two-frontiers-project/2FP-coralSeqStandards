# Sample metadata: data_packet/metadata/sample_metadata.csv, one row per DNA
# extract (160). This file is the only source of sample, kit, host and DNA-yield
# information in the pipeline.
#
# Each field-collected fragment was homogenised and split into aliquots that
# were extracted with different kits, and three fragments were taken from each
# colony. colony_id and fragment_id record that paired design. Libraries whose
# fragment of origin is unknown have no colony_id or fragment_id and are left
# out of the paired (within-fragment) analyses.

SAMPLE_METADATA_PATH <- "data_packet/metadata/sample_metadata.csv"

# The last character of every library ID encodes its extraction kit.
KIT_BY_SUFFIX <- c(A = "QIAGEN Blood & Tissue DNA Kit",
                   B = "QIAGEN PowerSoil DNA Kit",
                   C = "QIAGEN AllPrep Micro DNA Kit",
                   D = "MolYsis Microbiome Kit")
HOSTS <- c("Acropora sp.", "Stylophora pistillata", "Millepora dichotoma",
           "Pocillopora favosa", "Sclerophytum leptoclados")

# Full table, validated.
read_sample_table <- function() {
  x <- data.table::fread(SAMPLE_METADATA_PATH, na.strings = "")
  suffix <- substring(x$library_id, nchar(x$library_id))
  stopifnot(
    nrow(x) == 160L, !anyDuplicated(x$library_id),
    !anyNA(x[, .(library_id, host, kit, dna_conc_ng_ul)]),
    all(suffix %in% names(KIT_BY_SUFFIX)), all(x$kit == KIT_BY_SUFFIX[suffix]),
    all(x$host %in% HOSTS),
    # colony_id and fragment_id are both present or both missing
    identical(is.na(x$colony_id), is.na(x$fragment_id))
  )
  # Every fragment belongs to one colony and every colony to one host.
  known <- x[!is.na(fragment_id)]
  one_each <- function(key, value) all(tapply(value, key, data.table::uniqueN) == 1L)
  stopifnot(one_each(known$fragment_id, known$colony_id),
            one_each(known$colony_id, known$host),
            one_each(known$fragment_id, known$host))
  x
}

# Columns used by the analysis scripts. design = TRUE adds colony, fragment and
# fragment_unknown (TRUE where the fragment of origin is unknown).
read_sample_metadata <- function(design = FALSE) {
  x <- read_sample_table()
  meta <- data.frame(loccode = x$library_id, kit_full = x$kit, species = x$host)
  if (design) {
    meta$colony <- x$colony_id
    meta$fragment <- x$fragment_id
    meta$fragment_unknown <- is.na(x$fragment_id)
  }
  meta
}

# DNA concentration of every extract (ng/uL) and the DNA input to library
# preparation (ng).
read_dna_yield <- function() {
  x <- read_sample_table()
  data.frame(loccode = x$library_id, dna_conc_ng_ul = x$dna_conc_ng_ul,
             dna_input = x$library_input_dna_ng)
}

# Sequencing libraries. Six extracts were sequenced twice: once in the main run
# and again, more deeply, in the pilot runs M-23-394x/M-23-395x. Analyses that
# compare extracts use one library per extract, the main-run (primary) library.
# sample_id is the library name without the .cov suffix or filtered_ prefix.
is_repeat_library <- function(sample_id) {
  stopifnot(is.character(sample_id), !anyNA(sample_id))
  grepl("^M-23-39[45]", sample_id)
}
