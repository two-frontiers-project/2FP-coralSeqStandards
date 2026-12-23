# Eukaryotic XTree references (xtree_r232_2026/euk_merged.csv.gz) grouped as
# coral host or algal symbiont. Shared by all scripts that classify euk refs.
# Any reference not listed here stops the run.
euk_algae_refs <- c("Cladocopium_C15_plutea", "Cladocopium_goreaui",
                    "Cladocopium_infistulum", "Fugacium_kawagutii",
                    "Symbiodinium_microadriaticum")
euk_coral_refs <- c("Acropora_hemprichii", "Acropora_hyacinthus", "Acropora_loripes",
                    "Acropora_tenuis", "Coelastrea_aspera", "Dipsastraea_favus",
                    "Fungia_sp", "Galaxea_fascicularis", "Montipora_spumosa",
                    "Pachyseris_speciosa", "Platygyra_daedalea", "Pocillopora_damicornis",
                    "Pocillopora_verrucosa", "Porites_lutea", "Stylophora_pistillata")

euk_class_of <- function(ref) {
  unknown <- setdiff(unique(ref), c(euk_algae_refs, euk_coral_refs))
  if (length(unknown))
    stop("Unclassified eukaryotic references (add to scripts/euk_refs.R): ",
         paste(unknown, collapse = ", "))
  ifelse(ref %in% euk_algae_refs, "algae", "coral")
}
