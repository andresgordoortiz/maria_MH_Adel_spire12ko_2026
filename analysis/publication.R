#!/usr/bin/env Rscript
# Assemble the manuscript from validated current results; never overwrite an analysis.
.libPaths(c(normalizePath('analysis/renv/library'), .libPaths()))
options(warn = 1)
source('analysis/common.R')
source('analysis/publication_helpers.R')
source('analysis/rbp_helpers.R')
# Publication-only palette, adapted to the requested Lena/RBP visual references.
direction_colors <- c(down = '#2166AC', ndiff = '#BDBDBD', up = '#B2182B')
condition_colors <- c(Cont = '#777777', DKO = '#6A3D9A')
condition_labels <- c(Cont = 'Control', DKO = 'Double mutant')
signed_colors <- c('#2166AC', '#F7F7F7', '#B2182B')
suppressPackageStartupMessages(library(patchwork))
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1)
out <- if (length(args)) args[1] else 'results/SPIRE'
reserved_output <- identical(out, Sys.getenv('SPIRE_NEW_PUBLICATION_OUTPUT')) && dir.exists(out) &&
  !length(list.files(out, all.files = TRUE, no.. = TRUE))
if (file.exists(out) && !reserved_output) stop('Choose a new output directory: ', out)
for (d in c('figures', 'tables', 'source_data', 'text')) dir.create(file.path(out, d), recursive = TRUE)
input_files <- character()
read_input <- function(path) {
  stopifnot(file.exists(path))
  input_files <<- union(input_files, path)
  as.data.frame(fread(path))
}
tab <- function(study, name) read_input(file.path('reports', study, 'tables', paste0(name, '.csv')))
export <- function(x, name, directory = 'tables') fwrite(x, file.path(out, directory, paste0(name, '.csv')), na = 'NA')
studies <- c(spire = 'spire_final')
events <- groups <- list()
for (ds in names(studies)) {
  root <- file.path('reports', studies[[ds]])
  stopifnot(file.exists(file.path(root, 'COMPLETE')))
  path <- file.path(root, 'tables/analysis_parameters.json')
  input_files <- c(input_files, path, file.path(root, 'COMPLETE'))
  parameters <- jsonlite::fromJSON(path)
  stopifnot(parameters$dataset == 'spire_fastq',
    !parameters$legacy, parameters$fpr_max == .05, parameters$abs_deltapsi_min == .1,
    parameters$min_reads_all_samples == 10)
  groups[[ds]] <- unlist(parameters$samples)
  events[[ds]] <- tab(studies[[ds]], 'all_events')
  x <- events[[ds]]
  stopifnot(!anyDuplicated(x$EVENT), all(classify(x$FDR, x$deltapsi) == x$direction),
    all(abs(x$betasPsiB - x$betasPsiA - x$deltapsi) < 1e-8))
}
sheet <- read_input('config/spire_fastq.tsv')
stopifnot(identical(sheet$sample, names(groups$spire)), identical(sheet$condition, unname(groups$spire)))
sheet$experimental_unit <- 'independent biological replicate'
sheet$metadata_source <- 'Investigator confirmation, 2026-11-02'
export(sheet, 'S1_SPIRE_samples')
spire <- events$spire
original <- read_input('data/inputs/spire_fastq/betas_N10_nsim1000/csv/spire_fastq_all_events.csv')
stopifnot(identical(original$EVENT, spire$EVENT))
for (k in names(original)) stopifnot(isTRUE(all.equal(original[[k]], spire[[k]], tolerance = 1e-12)))
rm(original)
dge <- tab('spire_review', 'DGE_all_genes')
original_dge <- read_input('data/inputs/spire_fastq/dge/tables/differential/rnaseq/DKO_vs_Cont_SPIRE_DKO.deseq2.results.tsv')
stopifnot(identical(original_dge$gene_id, dge$gene_id))
for (k in c('log2FoldChange', 'pvalue', 'padj')) stopifnot(isTRUE(all.equal(original_dge[[k]], dge[[k]])))
dge$selected <- !is.na(dge$padj) & dge$padj <= .05
dge$direction <- ifelse(dge$selected, ifelse(dge$log2FoldChange > 0, 'up', 'down'), 'ndiff')
dds_path <- 'data/inputs/spire_fastq/dge/other/deseq2/rnaseq/DKO_vs_Cont_SPIRE_DKO.dds.rld.rds'
dds <- readRDS(dds_path); input_files <- c(input_files, dds_path)
design <- paste(deparse(attr(dds, 'design')), collapse = '')
stopifnot(design == '~0 + condition', attr(dds, 'test') == 'Wald')
export(data.frame(design = design, contrast = 'DKO - Cont', test = attr(dds, 'test'),
  fit = attr(attr(dds, 'dispersionFunction'), 'fitType'), source = dds_path), 'S1_DESeq2_design')
rm(dds)

sensitivity <- lapply(names(events), function(ds) {
  x <- events[[ds]]; x <- x[x$direction != 'ndiff', ]
  g <- groups[[ds]]; control <- 'Cont'
  cbind(x, psi_sensitivity(as.matrix(x[, names(g)[g == control]]),
    as.matrix(x[, names(g)[g != control]]), x$deltapsi))
})
names(sensitivity) <- names(events)
robust <- sensitivity$spire
export(robust, 'S3_SPIRE_selected_with_sensitivity')
export(spire, 'S3_SPIRE_all_tested_events')
export(dge, 'S2_SPIRE_all_gene_expression')
export(dge[dge$selected, ], 'S2_SPIRE_selected_gene_expression')

# Define division relevance from the question in the email; retain every matching event.
suppressPackageStartupMessages(library(org.Mm.eg.db))
division_terms <- c('GO:0051301' = 'cell division', 'GO:0051321' = 'meiotic cell cycle',
  'GO:0007051' = 'spindle organization', 'GO:0007059' = 'chromosome segregation')
counts <- spire %>% count(event_type, direction) %>% mutate(event_type = factor(event_type, c('EX', 'IR', 'Alt5', 'Alt3')))
export(counts, 'SPIRE_event_counts', 'source_data')
robust_summary <- bind_rows(lapply(names(sensitivity), function(ds) {
  x <- sensitivity[[ds]]
  data.frame(dataset = ds, selected = nrow(x), raw_direction_agrees = sum(x$raw_agrees_with_fit),
    leave_one_direction_agrees = sum(x$loo_same_direction),
    leave_one_min_10pp = sum(x$loo_min_signed_pp >= 10), complete_separation = sum(x$complete_separation))
}))
export(robust_summary, 'S3_sensitivity_summary')
print(robust_summary)

theme_set(publication_theme())
update_geom_defaults('text', list(family = 'Liberation Sans', size = 2.5))
figures <- data.frame()
save_figure <- function(p, name, title, height) {
  p <- p + plot_annotation(tag_levels = 'A', theme = publication_theme())
  for (ext in c('pdf', 'png')) ggsave(file.path(out, 'figures', paste0(name, '.', ext)),
    p, width = 180, height = height, units = 'mm', dpi = 450, bg = 'white',
    device = if (ext == 'pdf') grDevices::cairo_pdf else 'png')
  figures <<- rbind(figures, data.frame(figure = name, title = title, width_mm = 180, height_mm = height))
}
direction_scale <- function() scale_color_manual(values = direction_colors,
  breaks = c('down', 'ndiff', 'up'), labels = direction_labels, name = NULL)
pca_plot <- function(name, title) {
  if (name == 'Splicing_PCA') {
    m <- as.matrix(spire[, names(groups$spire)])
    variance <- apply(m, 1, var)
    ix <- which(variance >= 25 & spire$GENE %in% valid_genes(spire$GENE) & !spire$GENE %in% c('Spire1', 'Spire2'))
    ix <- ix[order(-variance[ix], spire$EVENT[ix])]
    ix <- ix[!duplicated(spire$GENE[ix])]
    pc <- prcomp(t(m[ix, ]), center = TRUE, scale. = FALSE)
    x <- data.frame(sample = names(groups$spire), group = unname(groups$spire), pc$x)
    v <- data.frame(component = seq_along(pc$sdev), fraction = pc$sdev^2/sum(pc$sdev^2))
    export(spire[ix, c('GENE', 'EVENT')], 'Splicing_PCA_features', 'source_data')
  } else {
    x <- tab('spire_review', paste0(name, '_coordinates'))
    v <- tab('spire_review', paste0(name, '_variance'))
  }
  export(x, paste0(name, '_coordinates'), 'source_data')
  export(v, paste0(name, '_variance'), 'source_data')
  ggplot(x, aes(PC1, PC2, shape = group, color = group)) + geom_point(size = 2.2) +
    ggrepel::geom_text_repel(aes(label = sub('SPIRE_', '', sample)), size = 2.3,
      seed = 42, max.overlaps = Inf, family = 'Liberation Sans', min.segment.length = 0, show.legend = FALSE) +
    scale_color_manual(values = condition_colors, labels = condition_labels) +
    scale_shape_manual(values = c(Cont = 1, DKO = 16), labels = condition_labels) +
    labs(title = title, subtitle = '3 independent biological replicates / condition; Spire1/2 excluded',
      x = sprintf('PC1 (%.1f%%)', 100*v$fraction[1]), y = sprintf('PC2 (%.1f%%)', 100*v$fraction[2]),
      shape = NULL, color = NULL)
}
sample_psi <- function(rows, ds) {
  g <- groups[[ds]]
  x <- rows[, c('GENE', 'EVENT', names(g))] %>% pivot_longer(all_of(names(g)), names_to = 'sample', values_to = 'PSI')
  x$group <- factor(unname(g[x$sample]), unique(unname(g)))
  x$label <- paste(x$GENE, x$EVENT, sep = '\n')
  x
}
norm <- read_input('data/inputs/spire_fastq/dge/tables/processed_abundance/rnaseq/all.normalised_counts.tsv')
samples <- names(groups$spire)
norm_rows <- match(dge$gene_id, norm$gene_id)
stopifnot(!anyDuplicated(norm$gene_id), !anyNA(norm_rows),
  isTRUE(all.equal(unname(rowMeans(norm[norm_rows, samples])), dge$baseMean, tolerance = 1e-12)))
target_genes <- c('Spire1', 'Spire2')
target <- inner_join(dge[dge$gene_name %in% target_genes, c('gene_id', 'gene_name')], norm, by = 'gene_id') %>%
  pivot_longer(all_of(samples), names_to = 'sample', values_to = 'normalized_count') %>%
  mutate(group = factor(groups$spire[sample], names(condition_labels)))
stopifnot(nrow(target) == length(target_genes)*length(samples),
  setequal(target$gene_name, target_genes), !anyDuplicated(target[, c('gene_name', 'sample')]))
export(target, 'SPIRE_target_expression', 'source_data')
qc <- tab('spire_review', 'RNAseq_alignment_QC')
qc$group <- unname(groups$spire[qc$Sample])
export(qc, 'S1_alignment_QC')
exons <- tab('spire_review', 'Target_exon_support_all_samples')
exons <- exons[exons$GENE %in% target_genes, ]
exon_start <- as.integer(sub('.*:([0-9]+)-.*', '\\1', exons$COORD))
exons$EVENT <- factor(exons$EVENT, unique(exons$EVENT[order(exons$GENE,
  ifelse(exons$GENE == 'Spire1', -exon_start, exon_start))]))
stopifnot(!anyDuplicated(exons[, c('EVENT', 'sample')]), all(table(exons$EVENT) == length(samples)),
  identical(unname(groups$spire[exons$sample]), exons$group),
  all(is.finite(exons$corrected_total) & exons$corrected_total >= 0))
export(exons, 'S1_target_exon_support')
exon_summary <- exons %>% group_by(GENE, EVENT, COORD) %>%
  summarise(min_control_support = min(corrected_total[group == 'Cont']),
    max_DKO_support = max(corrected_total[group == 'DKO']), .groups = 'drop') %>%
  mutate(supported_all_controls_lost_all_DKO = min_control_support >= 10 & max_DKO_support < 10)
export(exon_summary, 'S1_Target_exon_support_summary')
exonic_depth <- tab('spire_review', 'Target_exonic_depth') %>%
  left_join(dplyr::select(qc, sample = Sample, group, uniquely_mapped), by = 'sample') %>%
  mutate(mean_depth = aligned_bases/(end - start + 1), depth_per_million = mean_depth*1e6/uniquely_mapped)
stopifnot(!anyDuplicated(exonic_depth[, c('GENE', 'interval', 'sample')]),
  all(table(exonic_depth$GENE, exonic_depth$sample) == c(17, 15)),
  all(is.finite(exonic_depth$depth_per_million) & exonic_depth$depth_per_million >= 0))
export(exonic_depth, 'S1_target_exonic_depth')

# Merged interval numbers are not transcript exon numbers, especially for Spire1.
target_dge <- tab('spire_review', 'Target_gene_DGE') %>% filter(gene_name %in% target_genes)
export(target_dge, 'S1_Target_gene_DGE')
reference_exons <- fread(cmd = "gzip -dc data/reference/gencode.vM10.annotation.gtf.gz | grep -E 'gene_name \"Spire[12]\";'",
  sep = '\t', header = FALSE, quote = '') %>%
  filter(V3 == 'exon') %>%
  transmute(chrom = V1, start = V4, end = V5, strand = V7,
    transcript = sub('.*transcript_id "([^"]+)".*', '\\1', V9),
    isoform = sub('.*transcript_name "([^"]+)".*', '\\1', V9),
    exon = as.integer(sub('.*exon_number ([0-9]+);.*', '\\1', V9))) %>%
  inner_join(transmute(target_dge, GENE = gene_name, transcript = paste(transcript_id, transcript_version, sep = '.')),
    by = 'transcript', relationship = 'many-to-one')

export(robust[, c('GENE', 'EVENT', 'event_type', 'deltapsi', 'direction', 'raw_delta_pp', 'loo_min_pp', 'loo_max_pp', 'loo_same_direction')],
  'SPIRE_sensitivity', 'source_data')
thresholds <- expand.grid(FPR = c(.01, .025, .05), delta_pp = c(10, 15, 20))
thresholds$events <- vapply(seq_len(nrow(thresholds)), function(i)
  sum(spire$FDR <= thresholds$FPR[i] & abs(spire$deltapsi)*100 >= thresholds$delta_pp[i]), integer(1))
export(thresholds, 'S3_threshold_sensitivity')
vst <- read_input('data/inputs/spire_fastq/dge/tables/processed_abundance/rnaseq/all.vst.tsv')
joint_genes <- intersect(valid_genes(spire$GENE), valid_genes(dge$gene_name[is.finite(dge$padj)]))
selected_splicing <- intersect(joint_genes, valid_genes(robust$GENE))
selected_expression <- intersect(joint_genes, valid_genes(dge$gene_name[dge$selected]))
joint <- data.frame(GENE = joint_genes, expression_selected = joint_genes %in% selected_expression,
  splicing_selected = joint_genes %in% selected_splicing)
export(joint, 'S4_expression_splicing_gene_membership')
matt <- bind_rows(lapply(names(studies), function(ds) {
  x <- tab(studies[[ds]], 'Matt_all_feature_Wilcoxon_statistics'); x$dataset <- ds; x
}))
impact <- tab('spire_final', 'protein_impact_differential_events')
source('analysis/publication_inference.R')
native_motifs <- tab('rbp', 'RBP_all_motif_pvalues')
native_motifs <- native_motifs[native_motifs$dataset == 'spire', ]
export(native_motifs, 'S8_RBP_all_motif_pvalues')

gene_counts <- robust %>% filter(GENE %in% valid_genes(GENE)) %>% group_by(GENE) %>%
  summarise(selected_events = n(), event_directions = if (n_distinct(direction) == 2L) 'both' else direction[1],
    .groups = 'drop')
export(gene_counts, 'S5_SPIRE_selected_events_per_gene')
source('analysis/publication_panels.R')
export(bind_rows(ledger, data.frame(family = 'SPIRE matched-host Matt sensitivity', tests = nrow(effect_review),
  correction = 'BH across all matched sign tests in the feature review',
  notes = 'One median difference per eligible gene, feature and direction')), 'S1_inference_families')
export(figures, 'figure_manifest')
for (name in c('sample_correspondence', 'Expression_PCA_features'))
  export(tab('spire_review', name), paste0('S1_', name))
export(norm, 'S2_normalized_counts')
export(vst, 'S2_VST_expression')
export(matt, 'S7_Matt_all_feature_tests')
export(impact, 'S7_SPIRE_predicted_transcript_impact')
for (ds in names(studies)) {
  export(tab(studies[[ds]], 'GO_analysis_summary'), paste0('S6_', ds, '_GO_summary'))
  paths <- list.files(file.path('reports', studies[[ds]], 'tables'), pattern = '^GO_.*[.]rds$', full.names = TRUE)
  for (path in paths) {
    input_files <- union(input_files, path)
    object <- readRDS(path)
    if (!is.null(object)) export(object@result, paste0('S6_', ds, '_', sub('[.]rds$', '', basename(path)), '_all_terms'))
  }
}
summary_dge <- tab('spire_review', 'DGE_summary')
for (name in c('RESULTS', 'STORY', 'INFERENCE_REVIEW', 'HANDOFF')) {
  path <- paste0('docs/PUBLICATION_', name, '.md')
  input_files <- union(input_files, path)
  file.copy(path, file.path(out, 'text', paste0(name, '.md')))
}
for (name in c('METHODS', 'LEGENDS')) {
  path <- paste0('docs/PUBLICATION_', name, '.md')
  input_files <- c(input_files, path)
  lines <- readLines(path)
  lines <- gsub('[CLUSTER.md](CLUSTER.md)', 'the repository CLUSTER.md', lines, fixed = TRUE)
  lines <- gsub('[SOURCES.md](../analysis/SOURCES.md)', 'the repository SOURCES.md', lines, fixed = TRUE)
  lines <- gsub('[RMAPS3.md](../analysis/RMAPS3.md)', 'the repository RMAPS3.md', lines, fixed = TRUE)
  writeLines(lines, file.path(out, 'text', paste0(name, '.md')))
}
writeLines(c('# Supplementary tables and source data', '',
  'CSV files use comma separators, UTF-8, a header row and NA for missing values. Open them as data, preserving event/gene IDs as text. Tables are grouped by S1–S8 prefixes; split files are parts of the same logical table. Full tested universes and nonsignificant results are retained.', '',
  '| Table | Contents |', '|---|---|',
  '| S1 | Sample groups, saved DESeq2 design, inference-family ledger, alignment QC, Spire1/2 expression and exon support, historical-label correspondence and PCA feature IDs |',
  '| S2 | All and selected gene-expression statistics; normalized counts and VST values |',
  '| S3 | Every tested SPIRE event, selected events with raw-PSI sensitivity, and threshold sensitivity |',
  '| S4 | Division GO membership/evidence with unique-alias rescue, all mapped division events and corresponding expression results and expression/splicing intersection |',
  '| S5 | Candidate splicing event counts and directions for each named gene |',
  '| S6 | Revised primary and reference GO, expression GO, all selection sensitivities, mapping/alias audits, event-opportunity matched tests/nulls, the eight-list directional and cross-assay screen with driver IDs, and original tests for reference |',
  '| S7 | Ranked Matt feature review, all original tests, individual plotted measurements, Figure 2 effect sizes and background sensitivity, sequence-level GC and host-gene GC comparisons, and predicted transcript consequences |',
  '| S8 | Primary exact regional RBP-presence counts/tests with full-family BH, plus native motif-window minima |', '',
  '`source_data/` contains individual plotted measurements, division-event annotations, feature effects, GC profiles and RBP matrices. The expression MA measurements come from S2; event counts and effects can be reconstructed from S3/S5; functional and regional sequence panels use S6–S8. Current exact-test inference is identified by `q_BH`; RBP heatmaps instead display native rMAPS3 raw P values from S8_RBP_all_motif_pvalues. Original ontology-specific `p.adjust` remains a reference output. All source input files and generated table checksums are listed separately.', '',
  '## Field definitions', '',
  '- `FDR`: upstream betAS empirical per-event FPR, **not** BH-adjusted FDR. `invertedFDR` is 1−FPR. Zero has finite simulation resolution.',
  '- `deltapsi`, `betasPsiA/B`: fractions on 0–1 (signed for delta). Delta is double knockout minus control. Multiply by 100 for percentage points.',
  '- `PSI`, sample columns beginning SPIRE_, and fields ending `_pp`: percentages or percentage-point differences on a 0–100 scale, signed for differences.',
  '- `Pdiff`, `Fstat`: imported ancillary betAS statistics; neither is an additional publication selection filter.',
  '- `direction`: up/down if a row meets the assay-specific criteria. ndiff is displayed as Not Significant and includes genes with missing adjusted P. For splicing, ndiff covers events outside the joint FPR and effect-size criteria. `event_type`: EX (including ANN), IR, Alt5 or Alt3. `COMPLEX` retains the VAST annotation class.',
  '- `EVENT`: VASTDB event ID, including alternative-site suffixes. `GENE`/`gene_name`: mouse symbol; `gene_id`: Ensembl gene ID. Missing names do not remove events from event counts.',
  '- `COORD`, `FullCO`: original VAST GRCm38/mm10 coordinate annotations. Do not mix with GRCm39 annotations or assume they are BED zero-based intervals.',
  '- `baseMean`: arithmetic mean of normalized counts across all six samples. `log2FoldChange` and `lfcSE`: imported shrunken effect and accompanying uncertainty; `pvalue`/`padj` in S2 are original DESeq2 Wald P/BH-adjusted P. Missing padj is not set to one.',
  '- `raw_delta_pp`: knockout mean PSI minus control mean PSI. `raw_agrees_with_fit`: strict sign agreement. `loo_same_direction`: every one-sample omission agrees with the fitted sign. `loo_min_signed_pp`: smallest omission effect after orienting to the fitted sign; may be negative. `loo_min_pp`/`loo_max_pp`: signed range of omission effects, not a confidence interval.',
  '- `complete_separation`: strict separation of every knockout/control PSI in the fitted direction. `selected`: uses the documented expression or splicing criterion for that table.',
  '- GO `p.adjust`: BH within the corresponding ontology/background/gene-set analysis; `qvalue`: exported q-value; `geneID`: contributing genes. Current GO `q_BH` pools BP+CC+MF in the stated study/background/selection; `family_tests` gives its denominator. GOALL/EVIDENCEALL preserve inherited membership and evidence codes.',
  '- S5 `selected_events` counts distinct candidate VAST event IDs per gene. `event_directions` is up for increased use only, down for decreased use only, and both when a gene has candidates in both directions.',
  '- Matt `group1/group2`: comparison categories; `median1/median2`, `n1/n2`: actual group medians and event counts; `p.BH`: existing feature-family BH correction. Lengths are nucleotides.',
  '- Matt feature review: one row per event class and feature, ordered by the larger adjusted P of the two selected-versus-background tests. `difference` is selected median minus background median; `scaled_difference` divides by background IQR when positive. Direction suffixes identify the original contrasts. `figure` points to the displayed panel or Table S7.',
  '- Figure 2 sensitivity covers the 23 features that passed the original correction in both contrasts against background. `probability_higher` is the share of selected/background pairs with the higher selected value, counting ties as half. `near_zero` restricts the background to absolute fitted ΔPSI <5 percentage points. `simple` restricts EX to VAST-TOOLS class S. `stable` retains selected events with a same-direction raw change of at least 10 percentage points after each sample omission. `fmn2_background` comes from the local Matt reanalysis of published data. `matched_shift` is the median of within-gene differences. `matched_pooled_shift` uses the same genes and the overall background median. `q_matched` adjusts 46 gene-level sign tests. Lengths are nucleotides and GC is a fraction.',
  '- Primary S8 regional-presence `pvalue` is an exact Fisher/hypergeometric tail; `q_BH` covers all 5278 tests per study. `positive/n` and `background_positive/background_n` are motif-positive/total event counts. `log2_OR` adds 0.5 only for display; tests use integer counts. Native rMAPS3 minimum-window `pvalue` fields supply the heatmaps; their raw P values are distinct from exact regional-presence tests.',
  '- GO `odds_ratio`, `CI_low/CI_high` are conditional odds ratios and pointwise two-sided 95% exact intervals; they are not simultaneous FDR intervals. S6_GO_list_screen gives q_BH within each list and q_screen across every term and list. S6_GO_list_membership links Entrez IDs to input symbols and list definitions. S6_GO_list_summary gives the leading nominal term per list, its counts and both adjusted values.',
  '- GC profiles: `mean_GC` is percent GC; `se` is event-level standard error; `n` counts available events per bin. `position` is the bin center on a separate 0–1 scale within each region. IR `layout=coarse` has 30 bins; original fine IR summaries have 88 bins. Difference files subtract the matching background bin and combine SEs in quadrature.',
  '- Figure 1B `SPIRE_reference_exon_depth` gives the reference transcript, exon number and matching interval in Figure S3A for each animal. Figure S3 uses `S1_target_exonic_depth` for aligned-base depth and `S1_target_exon_support` for VAST-TOOLS corrected junction support before the all-sample N10 filter. Depth is normalized per million uniquely mapped reads and the table includes raw aligned bases and interval coordinates.',
  '- `SPIRE_feature_reference_comparison` retains median and quartile estimates across the same eligible genes under each reference. Length differences are in kb and GC differences are in percentage points.',
  '- `centered_PSI`: within-event median-centered PSI; `centered`: within-gene mean-centered VST. Plot saturation does not alter exported values.', ''), file.path(out, 'text/TABLES.md'))
writeLines(capture.output(sessionInfo()), file.path(out, 'sessionInfo.txt'))
export(AnnotationDbi::metadata(org.Mm.eg.db), 'annotation_metadata')
parameter_paths <- c('data/inputs/spire_fastq/dge/pipeline_info/params_2026-10-29_21-17-23.json',
  'data/inputs/spire_fastq/rnaseq/pipeline_info/params_2026-10-29_19-27-02.json',
  'data/inputs/spire_fastq/dge/pipeline_info/collated_versions.yml',
  'data/inputs/spire_fastq/dge/other/deseq2/rnaseq/DKO_vs_Cont_SPIRE_DKO.R_sessionInfo.log')
input_files <- unique(c(input_files, parameter_paths, 'analysis/publication.R', 'analysis/publication_helpers.R',
  'analysis/publication_panels.R', 'analysis/publication_inference.R', 'analysis/rbp_helpers.R', 'analysis/common.R', 'analysis/palettes.R', 'analysis/renv.lock',
  'analysis/target_exonic_depth.py', 'data/reference/gencode.vM10.annotation.gtf.gz',
  'analysis/package_publication.py', 'scripts/run_local_R.sh', 'renv.lock', 'docs/PPT Spire 1 and 2 for Andres.pptx',
  AnnotationDbi::dbfile(org.Mm.eg.db), AnnotationDbi::dbfile(GO.db::GO.db)))
export(data.frame(file = input_files, sha256 = vapply(input_files, function(path)
  digest::digest(file = path, algo = 'sha256'), character(1))), 'input_checksums')
stopifnot(nrow(robust) == sum(counts$n[counts$direction != 'ndiff']), sum(counts$n) == nrow(spire),
  sum(dge$selected) == summary_dge$padj005,
  all(robust_summary$leave_one_min_10pp <= robust_summary$leave_one_direction_agrees),
  nrow(figures) == 5, all(file.exists(file.path(out, 'figures', paste0(figures$figure, '.pdf')))))
writeLines('Validated publication assembly; figures and manuscript tables generated.', file.path(out, 'COMPLETE'))
cat('Publication assembly complete:', out, '\n')
