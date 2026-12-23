# Gram type from the GTDB lineage (prefixes such as "p__" already removed).
# Rules live in data_packet/metadata/gram_type_rules.csv (rank, taxon, gram,
# basis) so they can be reviewed and edited there. Precedence: domain (Archaea)
# > order > class > phylum. In this taxonomy Bacillota is one phylum that
# includes the diderm Negativicutes, so Bacillota is assigned by class.
# Stops on any lineage that no rule covers.
gram_rules <- data.table::fread("data_packet/metadata/gram_type_rules.csv",
                                colClasses = "character", na.strings = NULL)
stopifnot(all(gram_rules$rank %in% c("domain", "order", "class", "phylum")),
          !anyDuplicated(gram_rules[, .(rank, taxon)]),
          all(gram_rules$gram %in% c("Gram-positive", "Gram-negative", "Unassigned", "Archaea")))

gram_type <- function(domain, phylum, class, order) {
  # `rank_name`, not `rank`: inside a data.table frame a bare `rank` binds to the
  # column of that name, so the filter would match every row and precedence
  # would not be enforced. Subset with base R so no name can be captured.
  look <- function(rank_name, x) {
    keep <- which(gram_rules$rank == rank_name)
    stopifnot(length(keep) > 0)
    gram_rules$gram[keep][match(x, gram_rules$taxon[keep])]
  }
  dom <- sub("^d__", "", domain)
  g <- data.table::fcoalesce(look("domain", ifelse(dom == "Archaea", dom, NA_character_)),
                             look("order", order), look("class", class),
                             look("phylum", phylum))
  if (anyNA(g))
    stop("Lineages without a Gram rule (add to data_packet/metadata/gram_type_rules.csv): ",
         paste(unique(paste(domain, phylum, class, order)[is.na(g)]), collapse = ", "))
  g
}
gram_colors <- c("Gram-positive" = "#7B3294", "Gram-negative" = "#E08214",
                 "Unassigned" = "grey80", "Archaea" = "grey45")
