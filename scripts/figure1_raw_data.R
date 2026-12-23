# Figure 1: raw Num_reads_est, primary libraries only; no taxon filtering.
read_figure1_data <- function() {
  m <- read_sample_metadata()
  counts <- data.table::fread('data_packet/R1_read_counts.tsv', header = FALSE,
                            col.names = c('filename', 'count'))
  counts[, sample_id := sub('_L[0-9]+[.]R1[.]fa[.]gz$', '', filename)]
  counts[, repeat_library := grepl('^M-23-39[45]', sample_id)]
  primary <- counts[repeat_library == FALSE, sample_id]
  stopifnot(length(primary) == 135L, !anyDuplicated(primary),
            sum(counts$repeat_library) == 6L)
  load_alignment <- function(name, dataset_name) {
    z <- data.table::fread(file.path('data_packet/alignment', name),
      select = c('sample', 'dataset', 'Reference', 'Num_reads_est'), showProgress = FALSE)
    z <- z[dataset == dataset_name]
    z[, sample_id := sub('[.]cov$', '', sample)]
    z <- z[sample_id %in% primary]
    stopifnot(setequal(z$sample_id, primary), !anyNA(z$Num_reads_est),
              all(z$Num_reads_est >= 0), !anyDuplicated(z[, .(sample_id, Reference)]))
    z
  }
  raw <- load_alignment('xtree_r232_2026/bacteria_merged.csv.gz', 'baseline_bac_taxonomy_covs')
  clean <- load_alignment('xtree_r232_2026/bacteria_merged_decontam.csv', 'baseline_bac_taxonomy_covs')
  euk <- load_alignment('xtree_r232_2026/euk_merged.csv.gz', 'baseline_euk_taxonomy_covs')
  source('scripts/euk_refs.R')
  euk[, organism := euk_class_of(Reference)]
  ew <- data.table::dcast(euk[, .(reads = sum(Num_reads_est)), by = .(sample_id, organism)],
                         sample_id ~ organism, value.var = 'reads', fill = 0)
  for (v in c('coral', 'algae', 'other_euk')) {
    if (!v %in% names(ew)) ew[, (v) := 0]
    independent <- tapply(euk$Num_reads_est[euk$organism == v],
                          euk$sample_id[euk$organism == v], sum)
    expected <- independent[ew$sample_id]; expected[is.na(expected)] <- 0
    stopifnot(all(ew[[v]] == expected))
  }
  summarize <- function(b) {
    bt <- b[, .(reads_bac = sum(Num_reads_est)), by = sample_id]
    independent <- tapply(b$Num_reads_est, b$sample_id, sum)
    stopifnot(all(bt$reads_bac == independent[bt$sample_id]))
    z <- merge(bt, ew, by = 'sample_id')
    data.table::setnames(z, c('coral', 'algae', 'other_euk'),
                        c('reads_coral', 'reads_algae', 'reads_other_euk'))
    z[, loccode := stringr::str_extract(sample_id, '(?<=_)[A-Z][0-9]+[A-D](?=_)')]
    stopifnot(!anyNA(z$loccode))
    z <- merge(z, m, by = 'loccode')
    stopifnot(nrow(z) == 135L, !anyDuplicated(z$loccode), !anyNA(z))
    # Fractions of the three displayed groups; other eukaryotes are excluded.
    z[, total := reads_bac + reads_coral + reads_algae]
    stopifnot(all(z$total > 0))
    z[, `:=`(ra_bac = reads_bac / total, ra_coral = reads_coral / total,
              ra_algae = reads_algae / total)]
    stopifnot(all(abs(z$ra_bac + z$ra_coral + z$ra_algae - 1) < 1e-12))
    z
  }
  a <- summarize(raw); b <- summarize(clean)
  stopifnot(all(b$reads_bac[match(a$sample_id,b$sample_id)] <= a$reads_bac))
  yield <- merge(m, read_dna_yield(), by = 'loccode')
  stopifnot(nrow(yield) == 160L, !anyDuplicated(yield$loccode),
            !anyNA(yield$dna_conc_ng_ul))
  cat('Figure 1 verified: 135 primary libraries; raw Num_reads_est sums independently checked.\n',
      'Read fractions: bacteria / coral / algae, normalized across those three groups.\n',
      'Other eukaryotes excluded from both displayed counts and denominator.\n',
      'Supplement: decontamination only, no coverage or prevalence filtering.\n',
      'Yield: all 160 extracts; measured values unchanged.\n')
  print(a[, .(n=.N, mean_reads=mean(reads_bac), sd_reads=sd(reads_bac),
               mean_ra=mean(ra_bac), sd_ra=sd(ra_bac)), by=kit_full])
  for (g in c('species','kit_full'))
    print(aggregate(yield['dna_conc_ng_ul'], yield[g], function(x)c(n=length(x),mean=mean(x),sd=sd(x))))
  list(raw = a, decontam = b, yield = yield, counts = counts)
}

write_figure1_text <- function(d) {
  x <- d$raw
  n <- function(v) format(round(v), big.mark=',', scientific=FALSE, trim=TRUE)
  ms <- function(v) paste(n(mean(v)), '+/-', n(sd(v)))
  ra <- function(v) sprintf('%.3f +/- %.3f', mean(v), sd(v))
  cp <- x[x$species %in% c('Acropora sp.','Pocillopora favosa'), ]
  sin <- x[x$species == 'Sclerophytum leptoclados', ]; mil <- x[x$species == 'Millepora dichotoma', ]
  kit <- function(k) x[x$kit_full == k, ]
  mol <- kit('MolYsis Microbiome Kit')
  p1 <- paste0('We sequenced (paired end, 150 base pair reads) 135 samples to a median depth of ', n(median(d$counts[repeat_library == FALSE, count])), ' reads; we sequenced a subset of six samples a second time more deeply, to a median depth of ', n(median(d$counts[repeat_library == TRUE, count])), ' reads. To ascertain the metagenomic composition of the different samples, we used XTree, which employs a kmer-based approach to map reads back to two different indexed databases: the ReefGenomics database and Genome Taxonomy Database, to capture coral/symbiont and bacterial abundance, respectively. At the time of analysis, Millepora and Sclerophytum did not have reference databases in the ReefGenomics resources, so we expected limited alignment to their host genomes.')
  p2 <- paste0('Akin to DNA yields, domain-level composition of samples varied by host species (Figure 1B). Acropora and Pocillopora had the strongest host signal overall, consistent with their higher extraction yields (average coral-mapping reads ', ms(cp$reads_coral), '; average coral relative abundance ', ra(cp$ra_coral), '). For symbiont signal, Sclerophytum and Millepora showed the highest relative symbiont-mapping abundance (', ra(sin$ra_algae), '; and ', ra(mil$ra_algae), ', respectively), with Sclerophytum also showing the highest symbiont-mapping read counts (', ms(sin$reads_algae), ' reads per sample).')
  p3 <- paste0('Extraction methodology strongly biased bacterial detection across samples. Despite yielding the least DNA, the MolYsis kit produced the highest bacterial signal across hosts (average bacterial reads per sample ', ms(mol$reads_bac), '; average bacterial relative abundance ', ra(mol$ra_bac), '), suggesting preferential bacterial enrichment relative to host genomes. Conversely, the PowerSoil, Blood & Tissue, and AllPrep kits yielded comparatively low bacterial read counts (', ms(kit('QIAGEN PowerSoil DNA Kit')$reads_bac), ', ', ms(kit('QIAGEN Blood & Tissue DNA Kit')$reads_bac), ', and ', ms(kit('QIAGEN AllPrep Micro DNA Kit')$reads_bac), ' reads per sample, respectively), even when sequencing depth was high. Overall kit ranking by average bacterial reads captured is reported in Table 1.')
  path <- 'coral_results_corrected.txt'
  writeChar(paste(p1,p2,p3,sep=' '),path,eos=NULL)
  bytes <- readBin(path,'raw',n=file.info(path)$size)
  stopifnot(!any(bytes %in% as.raw(c(10,13))))
}
