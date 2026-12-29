# Main panels answer the biological question; three supplements hold supporting evidence.
polish <- function(p, title) p + labs(title = title, subtitle = NULL, caption = NULL)
heat_theme <- theme(panel.grid = element_blank(), panel.grid.major = element_blank(),
  panel.grid.major.y = element_blank(), panel.grid.major.x = element_blank(),
  axis.ticks = element_blank(), panel.border = element_blank())
usage_labels <- c(down = 'Decreased', ndiff = 'Background control', up = 'Increased')
tree_plot <- function(tree, n) ggplot(tree$segments) +
  geom_segment(aes(x, y, xend = xend, yend = yend), linewidth = .18, color = '#555555') +
  scale_x_reverse(expand = expansion(mult = c(.02, 0))) +
  scale_y_continuous(limits = c(.5, n + .5), expand = c(0, 0)) + theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

psi_heatmap <- function(ds) {
  x <- sensitivity[[ds]]
  m <- as.matrix(x[, names(groups[[ds]])]); rownames(m) <- x$EVENT
  m <- m - apply(m, 1, median)
  tree <- row_clustering(m)
  h <- sample_psi(x, ds); h$row <- tree$y[match(h$EVENT, x$EVENT)]
  h$centered_PSI <- as.vector(t(m))
  h$sample <- factor(h$sample, names(groups[[ds]]))
  h$group <- factor(h$group, names(condition_labels), unname(condition_labels))
  stopifnot(nrow(h) == length(m), all(h$PSI - rep(apply(as.matrix(x[, names(groups[[ds]])]), 1, median), each = ncol(m)) == h$centered_PSI))
  export(h, paste0(toupper(ds), '_clustered_PSI'), 'source_data')
  export(data.frame(EVENT = x$EVENT[tree$order], GENE = x$GENE[tree$order], event_type = x$event_type[tree$order]),
    paste0(toupper(ds), '_PSI_row_order'), 'source_data')
  p <- ggplot(h, aes(sample, row, fill = centered_PSI)) + geom_raster() +
    facet_grid(~group, scales = 'free_x', space = 'free_x') +
    scale_y_continuous(limits = c(.5, nrow(x)+.5), expand = c(0, 0)) +
    scale_x_discrete(labels = function(s) sub('SPIRE_(Cont|DKO)_', '', s)) +
    scale_fill_gradient2(low = signed_colors[1], mid = signed_colors[2], high = signed_colors[3],
      limits = c(-50, 50), oob = scales::squish, breaks = c(-50, 0, 50), name = 'PSI − row median (%)') +
    labs(x = 'Biological replicate', y = NULL, title = paste(format(nrow(x), big.mark = ','), 'splicing-event profiles')) +
    heat_theme + theme(axis.text.y = element_blank(), legend.position = 'bottom')
  wrap_elements(full = tree_plot(tree, nrow(x)) + p + plot_layout(widths = c(.13, 1)))
}
event_counts <- function(ds) {
  x <- sensitivity[[ds]] %>% count(event_type, direction)
  x$event_type <- factor(x$event_type, c('EX', 'IR', 'Alt5', 'Alt3'))
  export(x, paste0(toupper(ds), '_selected_event_counts'), 'source_data')
  ggplot(x, aes(event_type, n, fill = direction)) + geom_col(position = position_dodge(.8), width = .65) +
    geom_text(aes(label = n), position = position_dodge(.8), vjust = -.4) +
    scale_fill_manual(values = direction_colors, labels = usage_labels, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, .15))) +
    labs(x = 'Event class', y = 'Selected events', title = sprintf('%s candidate splicing events', scales::comma(sum(x$n))),
      subtitle = sprintf('%s increased use · %s decreased use',
        sum(x$n[x$direction == 'up']), sum(x$n[x$direction == 'down'])))
}
# Keep empirical zeros on a separate row above the positive log-scale observations.
volcano <- spire %>% transmute(delta_pp = 100*deltapsi, FPR = FDR, direction)
zero_row <- -log10(min(volcano$FPR[volcano$FPR > 0])) + .6
volcano$height <- -log10(pmax(volcano$FPR, .Machine$double.xmin))
volcano$height[volcano$FPR == 0] <- zero_row
background <- volcano %>% filter(direction == 'ndiff') %>% count(delta_pp = round(delta_pp), FPR, height)
candidates <- volcano %>% filter(direction != 'ndiff')
stopifnot(sum(background$n) + nrow(candidates) == nrow(spire), nrow(candidates) == nrow(robust))
export(background, 'SPIRE_volcano_background', 'source_data')
p_volcano <- ggplot() +
  geom_hline(yintercept = zero_row - .3, color = '#DBDBDB', linewidth = .3) +
  geom_point(data = background, aes(delta_pp, height, alpha = log10(n + 1)), color = '#777777', size = .5) +
  scale_alpha_continuous(range = c(.13, .85), guide = 'none') +
  geom_vline(xintercept = c(-10, 10), linetype = 'dashed', linewidth = .3, color = '#6D6D6D') +
  geom_hline(yintercept = -log10(.05), linetype = 'dashed', linewidth = .3, color = '#6D6D6D') +
  geom_point(data = candidates, aes(delta_pp, height, color = direction), size = .68, alpha = .65) +
  scale_color_manual(values = direction_colors, guide = 'none') +
  scale_x_continuous(limits = c(-100, 100), breaks = seq(-100, 100, 50), expand = expansion(mult = .02)) +
  scale_y_continuous(breaks = c(0, 1, -log10(.05), 2, 3, zero_row), labels = c('1', '0.1', '0.05', '0.01', '0.001', 'Zero'),
    expand = expansion(mult = c(.03, .04))) +
  labs(title = sprintf('%s candidates · %s tested events',
      scales::comma(nrow(candidates)), scales::comma(nrow(spire))),
    subtitle = sprintf('%s map to %s genes · %d lack a gene symbol',
      scales::comma(sum(gene_counts$selected_events)), scales::comma(nrow(gene_counts)),
      nrow(candidates) - sum(gene_counts$selected_events)),
    x = 'Fitted ΔPSI (mutant − control, pp)', y = 'Per-event false-positive rate')

ma <- dge[is.finite(dge$baseMean) & dge$baseMean > 0 & is.finite(dge$log2FoldChange), ]
ma <- ma[order(ma$selected), ]
export(ma, 'SPIRE_expression_MA', 'source_data')
ma_targets <- ma[ma$gene_name %in% c('Spire1', 'Spire2'), ]
stopifnot(nrow(ma_targets) == 2, setequal(ma_targets$gene_name, c('Spire1', 'Spire2')))
p_ma <- ggplot(ma, aes(baseMean, log2FoldChange)) +
  geom_hline(yintercept = 0, color = '#AAAAAA', linewidth = .3) +
  geom_point(aes(color = direction), size = .65, alpha = .65) +
  geom_point(data = ma_targets, aes(fill = direction), shape = 21, size = 2, stroke = .4, color = '#222222') +
  scale_fill_manual(values = direction_colors, guide = 'none') +
  ggrepel::geom_text_repel(data = ma_targets,
    aes(label = gene_name), seed = 42, size = 2.5, fontface = 'italic', family = 'Liberation Sans',
    point.padding = .45, min.segment.length = 0, max.overlaps = Inf) +
  scale_x_log10(breaks = 10^(0:5), labels = scales::label_comma()) + direction_scale() +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = 'Mean normalized counts across all six samples', y = 'log₂ fold change',
    title = sprintf('%d differentially expressed genes', sum(dge$selected)),
    subtitle = sprintf('%d decreased, %d increased', sum(dge$direction == 'down'), sum(dge$direction == 'up')))

# The email asks about division-related splicing, so show all annotated events, without a top-gene ranking.
division_plot_data <- inner_join(division_selected[!division_selected$GENE %in% c('Spire1', 'Spire2'), ],
  unique(division[, c('SYMBOL', 'GOALL', 'term')]), by = c('GENE' = 'SYMBOL'), relationship = 'many-to-many')
division_plot_data$term <- factor(division_plot_data$term, rev(unname(division_terms)))
export(division_plot_data, 'SPIRE_division_event_annotations', 'source_data')
stopifnot(setequal(division_plot_data$EVENT, division_selected$EVENT))
category_counts <- division_plot_data %>% group_by(term) %>% summarise(events = n(), genes = n_distinct(GENE), .groups = 'drop')
labels <- setNames(paste0(category_counts$term, '\n', category_counts$events, ' events / ', category_counts$genes, ' genes'), category_counts$term)
p_division <- ggplot(division_plot_data, aes(100*deltapsi, term, color = event_type)) +
  geom_vline(xintercept = 0, color = '#999999', linewidth = .3) +
  geom_point(position = position_jitter(width = 0, height = .16, seed = 42), size = 1.35, alpha = .65) +
  scale_y_discrete(labels = labels) +
  scale_color_manual(values = c(EX = '#6A3D9A', IR = '#1B9E77', Alt5 = '#D95F02', Alt3 = '#7570B3'), name = 'Event class') +
  labs(x = 'Fitted ΔPSI (mutant − control, %)', y = NULL,
    title = sprintf('%d distinct events in %d division-annotated genes', n_distinct(division_plot_data$EVENT), n_distinct(division_plot_data$GENE)), subtitle = 'Rows overlap across GO categories')


# Each feature is keyed by event class because Matt reuses names across classes.
feature_spec <- data.frame(event_type = rep(c('EX', 'IR'), each = 5),
  feature = c('UPINTRON_MEDIANLENGTH', 'DOINTRON_MEDIANLENGTH', 'MEDIAN_EXON_NUMBER', 'EXON_GCC', 'EXON_LENGTH',
    'MAXENTSCR_HSAMODEL_5SS', 'INTRON_5SS_20INT10EX_GCC', 'INTRON_LENGTH', 'INTRON_GCC', 'UPEXON_GCC'),
  label = c('Upstream intron length', 'Downstream intron length', 'Exon number', 'Exon GC content', 'Target-exon length',
    '5′ splice-site score', '5′ splice-site GC (30 nt)', 'Retained-intron length', 'Intron GC content', 'Upstream-exon GC'),
  axis = c('Length (nt)', 'Length (nt)', 'Median exon number', 'GC (%)', 'Length (nt)',
    'Maximum entropy score', 'GC (%)', 'Length (nt)', 'GC (%)', 'GC (%)'),
  figure = c('2A', '2A', 'S2C', 'S2A', 'S2B', '2C', 'S2F', 'S2E', 'S2D', '2C'))
feature_review <- matt %>% filter(group2 == 'ndiff') %>%
  transmute(event_type, feature, group1, p.BH, difference,
    scaled_difference = if_else(background_IQR > 0, difference / background_IQR, NA_real_)) %>%
  pivot_wider(names_from = group1, values_from = c(p.BH, difference, scaled_difference)) %>%
  left_join(feature_spec[, c('event_type', 'feature', 'figure')], by = c('event_type', 'feature')) %>%
  mutate(figure = replace_na(figure, 'Table S7')) %>%
  arrange(event_type, pmax(p.BH_up, p.BH_down), feature)
export(feature_review, 'S7_Matt_feature_review')
review_tests <- feature_review %>% filter(p.BH_up <= .05, p.BH_down <= .05) %>%
  dplyr::select(event_type, feature, figure) %>% inner_join(matt, by = c('event_type', 'feature')) %>%
  filter(group2 == 'ndiff')

feature_tests <- inner_join(matt, feature_spec, by = c('event_type', 'feature')) %>% filter(group2 == 'ndiff')
feature_tests$scaled_difference <- feature_tests$difference / feature_tests$background_IQR
feature_tests$group1 <- factor(feature_tests$group1, c('down', 'up'))
stopifnot(nrow(feature_tests) == nrow(feature_spec)*2, all(is.finite(feature_tests$scaled_difference)))
export(feature_tests, 'Reference_feature_effects', 'source_data')
feature_values <- list()
for (ds in names(studies)) for (kind in c('EX', 'IR')) {
  path <- file.path('data/processed/spire_fastq/matt', kind, paste0('spire_fastq_', kind, '_matt_with_',
    if (kind == 'EX') 'efeatures' else 'ifeatures', '.tab'))
  input_files <- union(input_files, path)
  measured <- union(feature_spec$feature[feature_spec$event_type == kind],
    review_tests$feature[review_tests$event_type == kind])
  x <- as.data.frame(fread(path, select = c('EVENT', 'DATASET', measured),
    na.strings = c('NA', '', 'nan', '-nan', 'NaN')))
  stopifnot(!anyDuplicated(x$EVENT), all(x$EVENT %in% events[[ds]]$EVENT),
    all(x$DATASET == events[[ds]]$direction[match(x$EVENT, events[[ds]]$EVENT)]))
  x$dataset <- ds; x$event_type <- kind
  feature_values[[paste(ds, kind)]] <- pivot_longer(x, all_of(measured),
    names_to = 'feature', values_to = 'value')
}
measured_values <- bind_rows(feature_values) %>% filter(is.finite(value)) %>%
  mutate(DATASET = factor(DATASET, c('ndiff', 'down', 'up')))
feature_values <- semi_join(measured_values, feature_spec, by = c('event_type', 'feature'))
# Verify plotting distributions against the exact populations used by the saved tests.
for (i in seq_len(nrow(feature_tests))) {
  z <- feature_tests[i, ]; x <- subset(feature_values, dataset == z$dataset & feature == z$feature & as.character(DATASET) == as.character(z$group1))
  stopifnot(nrow(x) == z$n1, isTRUE(all.equal(median(x$value), z$median1)))
  x <- subset(feature_values, dataset == z$dataset & feature == z$feature & DATASET == 'ndiff')
  stopifnot(nrow(x) == z$n2, isTRUE(all.equal(median(x$value), z$median2)))
}
export(feature_values, 'S7_feature_measurements')

review_values <- measured_values %>%
  semi_join(review_tests, by = c('event_type', 'feature')) %>%
  inner_join(spire[, c('EVENT', 'GENE', 'COMPLEX', 'deltapsi')], by = 'EVENT', relationship = 'many-to-one')
reference_medians <- review_values %>% filter(DATASET == 'ndiff', abs(deltapsi) < .05) %>%
  group_by(event_type, feature) %>% summarise(near_zero_n = n(), near_zero_median = median(value), .groups = 'drop')
stable_medians <- review_values %>% filter(EVENT %in% robust$EVENT[robust$loo_min_signed_pp >= 10]) %>%
  group_by(event_type, feature, DATASET) %>% summarise(stable_n = n(), stable_median = median(value), .groups = 'drop')
simple_medians <- review_values %>% filter(event_type == 'EX', COMPLEX == 'S') %>%
  group_by(event_type, feature, DATASET) %>% summarise(n = n(), median = median(value), .groups = 'drop') %>%
  pivot_wider(names_from = DATASET, values_from = c(n, median), names_prefix = 'simple_')
fmn2_reference <- tab('fmn2_final', 'Matt_all_feature_Wilcoxon_statistics') %>%
  filter(group1 == 'up', group2 == 'ndiff') %>%
  transmute(event_type, feature, fmn2_background_n = n2, fmn2_background_median = median2)
host_features <- review_values %>% filter(GENE %in% valid_genes(GENE)) %>%
  group_by(event_type, feature, DATASET, GENE) %>% summarise(value = median(value), .groups = 'drop')
host_pairs <- host_features %>% filter(DATASET != 'ndiff') %>%
  inner_join(host_features %>% filter(DATASET == 'ndiff') %>% transmute(event_type, feature, GENE, host_bg = value),
    by = c('event_type', 'feature', 'GENE'), relationship = 'many-to-one') %>%
  inner_join(review_tests[, c('event_type', 'feature', 'group1', 'median2')],
    by = c('event_type', 'feature', 'DATASET' = 'group1'), relationship = 'many-to-one') %>%
  mutate(host_difference = value - host_bg)
matched_features <- host_pairs %>%
  group_by(event_type, feature, DATASET) %>%
  summarise(matched_genes = n(), matched_bg_median = median(host_bg),
    matched_pooled_shift = median(value - median2), matched_shift = median(host_difference),
    genes_higher = sum(host_difference > 1e-10), genes_lower = sum(host_difference < -1e-10), .groups = 'drop') %>%
  mutate(p_matched = pmin(1, 2*pbinom(pmin(genes_higher, genes_lower), genes_higher + genes_lower, .5)),
    q_matched = p.adjust(p_matched, 'BH'))
effect_review <- review_tests %>% dplyr::select(event_type, feature, figure, group1, n1, n2, median1, median2, difference, p.BH) %>%
  left_join(reference_medians, by = c('event_type', 'feature')) %>%
  left_join(fmn2_reference, by = c('event_type', 'feature')) %>%
  left_join(simple_medians, by = c('event_type', 'feature')) %>%
  left_join(stable_medians, by = c('event_type', 'feature', 'group1' = 'DATASET')) %>%
  left_join(matched_features, by = c('event_type', 'feature', 'group1' = 'DATASET'))
effect_review$probability_higher <- vapply(seq_len(nrow(effect_review)), function(i) {
  test <- effect_review[i, ]
  x <- subset(review_values, event_type == test$event_type & feature == test$feature)
  a <- x$value[x$DATASET == test$group1]
  b <- x$value[x$DATASET == 'ndiff']
  unname(wilcox.test(a, b, exact = FALSE)$statistic / (length(a)*length(b)))
}, numeric(1))
stopifnot(nrow(effect_review) == nrow(review_tests), all(is.finite(effect_review$q_matched)),
  all(is.finite(effect_review$fmn2_background_median)), all(effect_review$stable_n <= effect_review$n1))
export(effect_review, 'S7_Figure_2_feature_sensitivity')

# Reconcile whole-intron Matt GC with the event subset used for spatial profiles.
gc_audit <- list()
for (ds in names(studies)) {
  path <- 'data/processed/spire_fastq/matt/IR/spire_fastq_IR_matt_with_ifeatures.tab'
  x <- as.data.frame(fread(path, select = c('EVENT', 'DATASET', 'INTRON_GCC', 'SEQ_INTRON',
    'INTRON_5SS_20INT10EX_GCC', 'SEQ_INTRON_5SS_20INT10EX')))
  stopifnot(all(grepl('^[ACGTacgt]{30}$', x$SEQ_INTRON_5SS_20INT10EX)),
    all(abs(sequence_gc(x$SEQ_INTRON_5SS_20INT10EX) - x$INTRON_5SS_20INT10EX_GCC) < 1e-12))
  x[c('SEQ_INTRON_5SS_20INT10EX', 'INTRON_5SS_20INT10EX_GCC')] <- NULL
  x$sequence_GC <- sequence_gc(x$SEQ_INTRON); x$SEQ_INTRON <- NULL
  stopifnot(all(abs(x$INTRON_GCC - x$sequence_GC) < 1e-12))
  manifest <- tab(studies[[ds]], 'GC_gradient_IR_event_manifest')
  x$in_spatial_profile <- x$EVENT %in% manifest$EVENT; x$dataset <- ds
  gc_audit[[ds]] <- x
}
gc_audit <- bind_rows(gc_audit)
export(gc_audit, 'S7_intron_GC_sequence_audit')
export(gc_audit %>% group_by(dataset, DATASET) %>% summarise(n = n(),
  Matt_mean_percent = 100*mean(INTRON_GCC), Matt_median_percent = 100*median(INTRON_GCC),
  profile_subset_n = sum(in_spatial_profile),
  profile_subset_mean_percent = 100*mean(sequence_GC[in_spatial_profile]),
  max_absolute_disagreement = max(abs(INTRON_GCC - sequence_GC)), .groups = 'drop'), 'S7_intron_GC_audit_summary')

feature_summaries <- feature_values %>% group_by(dataset, feature, DATASET) %>%
  summarise(n = n(), median = median(value), q25 = quantile(value, .25), q75 = quantile(value, .75),
    mean = mean(value), minimum = min(value), maximum = max(value), .groups = 'drop')
stopifnot(sum(feature_summaries$n) == nrow(feature_values),
  all(feature_summaries$q25 <= feature_summaries$median & feature_summaries$median <= feature_summaries$q75))
for (feature_name in feature_spec$feature)
  export(subset(feature_summaries, feature == feature_name),
    paste0('SPIRE_', feature_name, '_display_summary'), 'source_data')

feature_distribution <- function(ds, feature, title, subtitle = NULL) {
  x <- feature_values[feature_values$dataset == ds & feature_values$feature == feature, ]
  stats <- feature_tests[feature_tests$dataset == ds & feature_tests$feature == feature, ]
  sizes <- table(x$DATASET)
  group_labels <- paste0(c('Background', 'Decreased', 'Increased'), '\nn=', scales::comma(as.integer(sizes)))
  stats$label <- sub('e-0*', 'e−', sprintf('q=%.2g', stats$p.BH))
  summary <- feature_summaries[feature_summaries$dataset == ds & feature_summaries$feature == feature, ]
  p <- ggplot(x, aes(DATASET, value, fill = DATASET, color = DATASET)) +
    geom_hline(yintercept = summary$median[summary$DATASET == 'ndiff'], linewidth = .3,
      linetype = 'dotted', color = '#999999') +
    geom_boxplot(width = .48, alpha = .22, outlier.shape = NA, linewidth = .4) +
    geom_point(data = summary, aes(y = median), shape = 21, fill = 'white', size = 1.8, stroke = .5) +
    geom_text(data = stats, aes(x = group1, label = label, color = group1),
      y = Inf, vjust = -.7, size = 2.45, inherit.aes = FALSE) +
    scale_x_discrete(limits = names(sizes), labels = group_labels) +
    scale_color_manual(values = direction_colors, guide = 'none') +
    scale_fill_manual(values = direction_colors, guide = 'none') +
    labs(x = NULL, y = stats$axis[1], title = title, subtitle = subtitle) +
    theme(axis.text.x = element_text(size = 6.4, lineheight = .98),
      plot.title = element_text(margin = margin(b = if (is.null(subtitle)) 17 else 4)),
      plot.subtitle = element_text(margin = margin(b = 16)))
  view <- NULL
  if (stats$axis[1] == 'GC (%)') {
    ticks <- if (stats$figure[1] == 'S2F') seq(0, .8, .2) else seq(0, .75, .15)
    view <- range(ticks)
    p <- p + scale_y_continuous(breaks = ticks, labels = scales::label_number(scale = 100))
  } else if (feature == 'EXON_LENGTH') {
    view <- c(20, 500)
    p <- p + scale_y_log10(breaks = c(20, 50, 100, 200, 500))
  } else {
    p <- p + scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale()))
  }
  p + coord_cartesian(ylim = view, clip = 'off')
}

rbp_heatmap <- function(ds, kind) {
  df <- rbp_panel_data(native_motifs, kind)
  collapsed <- df %>% group_by(RBP, direction, region) %>%
    summarise(pvalue = min(pvalue), score = max(score), .groups = 'drop')
  top <- collapsed %>% group_by(RBP) %>% summarise(score = max(score), .groups = 'drop') %>%
    arrange(desc(score), RBP) %>% slice_head(n = if (kind == 'EX') 30 else 15) %>% pull(RBP)
  regions <- rbp_regions(kind)
  h <- expand_grid(RBP = top, direction = c('up', 'down'), region = regions$region) %>%
    left_join(collapsed, by = c('RBP', 'direction', 'region')) %>% mutate(score = replace_na(score, 0), pvalue = replace_na(pvalue, 1),
      column = paste(region, direction), position = match(direction, c('down', 'up')))
  columns <- as.vector(t(outer(regions$region, c('up', 'down'), paste)))
  wide <- h %>% dplyr::select(RBP, column, score) %>% pivot_wider(names_from = column, values_from = score)
  m <- as.matrix(as.data.frame(wide)[, columns]); rownames(m) <- wide$RBP
  deviation <- apply(m, 1, sd); deviation[deviation == 0] <- 1
  tree <- row_clustering((m - rowMeans(m))/deviation)
  h$row <- tree$y[match(h$RBP, rownames(m))]; h$region <- factor(h$region, regions$region)
  stopifnot(nrow(h) == length(top)*nrow(regions)*2, !anyNA(h$row),
    all(h$pvalue >= 0 & h$pvalue <= 1), all(abs(h$score + log10(pmax(h$pvalue, 1e-300))) < 1e-12))
  export(h, paste0(toupper(ds), '_RBP_', kind, '_heatmap'), 'source_data')
  export(data.frame(RBP = rownames(m)[tree$order]), paste0(toupper(ds), '_RBP_', kind, '_row_order'), 'source_data')
  labs_region <- if (kind == 'EX') c('Up.\nexon 3′', 'Up.\nintron 5′', 'Up.\nintron 3′',
    'Cassette\n5′', 'Cassette\n3′', 'Down.\nintron 5′', 'Down.\nintron 3′', 'Down.\nexon 5′') else
    c('Upstream\nexon 5′', 'Upstream\nexon 3′', 'Retained\nintron', 'Downstream\nexon 5′', 'Downstream\nexon 3′')
  title <- if (kind == 'EX') 'Cassette-exon motifs' else 'Retained-intron motifs'
  arrows <- distinct(h, region, direction, position)
  arrows$label <- c(down = '↓', up = '↑')[arrows$direction]
  ggplot(h, aes(position, row, fill = score)) + geom_tile(width = .96, height = .84) +
    geom_text(data = arrows, aes(position, length(top) + 1.19, label = label, color = direction),
      inherit.aes = FALSE, fontface = 'bold', size = 4.5) +
    facet_grid(~region, labeller = as_labeller(setNames(labs_region, regions$region))) +
    scale_x_continuous(limits = c(.5, 2.5), expand = c(0, 0), breaks = NULL) +
    scale_y_continuous(limits = c(.5, length(top)+1.98), expand = c(0, 0),
      breaks = tree$y, labels = rownames(m)) +
    scale_color_manual(values = direction_colors, guide = 'none') +
    scale_fill_viridis_c(option = 'cividis', direction = -1, limits = c(0, 8), oob = scales::squish,
      breaks = c(0, 4, 8), labels = c('0', '4', '≥8'), name = '−log₁₀ raw P') +
    guides(fill = guide_colorbar(barwidth = grid::unit(27, 'mm'), barheight = grid::unit(2.5, 'mm'))) +
    labs(x = NULL, y = NULL, title = title, subtitle = 'rMAPS3') + heat_theme +
    theme(axis.text.y = element_text(size = 8.1, margin = margin(r = 4)),
      strip.text = element_text(size = 6.6, lineheight = .98, margin = margin(3, 0, 3, 0)),
      panel.spacing.x = grid::unit(1.15, 'mm'), plot.title.position = 'plot',
      plot.title = element_text(size = 10, margin = margin(b = 3)),
      plot.subtitle = element_text(size = 7.4, margin = margin(b = 4)))
}

# Retain the positional profiles alongside the sequence-feature source data.
export_gc_profile <- function(ds, kind) {
  level <- if (kind == 'IR') 'coarse' else 'fine'
  x <- tab(studies[[ds]], paste0('GC_gradient_', kind, '_', level, '_directions'))
  stopifnot(!anyDuplicated(x[, c('category', 'bin')]), all(is.finite(x$mean_GC)),
    all(is.finite(x$se) & x$se >= 0), all(x$n >= 2))
  regions <- x %>% group_by(region) %>% summarise(start = min(bin)-.5, end = max(bin)+.5, .groups = 'drop') %>% arrange(start)
  i <- match(x$region, regions$region)
  x$position <- (x$bin-regions$start[i])/(regions$end[i]-regions$start[i])
  x$layout <- level
  x$region <- factor(x$region, regions$region)
  stopifnot(all(x$position > 0 & x$position < 1), nrow(regions) == 5)
  export(x, paste0(toupper(ds), '_GC_', kind, '_profiles'), 'source_data')
  if (kind == 'IR') export(tab(studies[[ds]], 'GC_gradient_IR_fine_directions'),
    paste0(toupper(ds), '_GC_IR_fine_reference'), 'source_data')
  bg <- x[x$category == 'ndiff', c('bin', 'mean_GC', 'se')]
  names(bg)[-1] <- c('background', 'background_se')
  x <- merge(x[x$category != 'ndiff', ], bg, by = 'bin')
  x$mean_GC <- x$mean_GC - x$background
  x$se <- sqrt(x$se^2 + x$background_se^2)
  export(x, paste0(toupper(ds), '_GC_', kind, '_difference'), 'source_data')
}
stability_plot <- function(ds) {
  x <- sensitivity[[ds]] %>% group_by(event_type) %>% summarise(
    `Same direction` = mean(loo_same_direction), `At least 10% ΔPSI` = mean(loo_min_signed_pp >= 10),
    .groups = 'drop') %>% pivot_longer(-event_type)
  x$event_type <- factor(x$event_type, c('EX', 'IR', 'Alt5', 'Alt3'))
  export(x, paste0(toupper(ds), '_display_stability'), 'source_data')
  ggplot(x, aes(event_type, value, fill = name)) + geom_col(position = 'dodge', width = .65) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), labels = scales::label_percent()) +
    scale_fill_manual(values = c('#999999', '#222222'), name = NULL) +
    labs(x = 'Event class', y = 'Selected events', title = 'Stability after each single-sample omission')
}

# Exon numbers follow slides 2, 3 and 5 of the validation deck.
allele <- bind_rows(
  data.frame(gene = 'Spire1', exon = c(6:9, 6, 9), position = c(2:5, 2, 5),
    state = rep(c('Floxed', 'After Cre'), c(4, 2)), targeted = c(FALSE, TRUE, TRUE, rep(FALSE, 3))),
  data.frame(gene = 'Spire2', exon = c(3:8, 3, 8), position = c(1:6, 1, 6),
    state = rep(c('Floxed', 'After Cre'), c(6, 2)), targeted = c(FALSE, rep(TRUE, 4), rep(FALSE, 3))))
allele$state <- factor(allele$state, c('After Cre', 'Floxed'))
p_allele <- ggplot(allele, aes(position, state)) +
  geom_line(aes(group = state), linewidth = .5, color = '#646068') +
  geom_tile(aes(fill = targeted), width = .82, height = .42) +
  geom_text(aes(label = exon), color = 'white', fontface = 'bold', size = 2.9) +
  facet_wrap(~gene, ncol = 1) +
  scale_fill_manual(values = c('TRUE' = '#6A3D9A', 'FALSE' = '#504C53'), guide = 'none') +
  scale_x_continuous(breaks = NULL, limits = c(.5, 6.5), expand = expansion()) +
  scale_y_discrete(expand = expansion(add = .55)) +
  labs(title = 'Conditional alleles', subtitle = 'Floxed exons in purple',
    x = NULL, y = NULL) + heat_theme

sample_number <- function(s) sub('SPIRE_(Cont|DKO)_', '', s)
target$sample <- factor(target$sample, samples)
target_q <- dge$padj[match(target_genes, dge$gene_name)]
target_strip <- setNames(sprintf('%s  ·  q = %.3g', target_genes, target_q), target_genes)
animal_scales <- list(scale_color_manual(values = condition_colors, labels = condition_labels, name = NULL),
  scale_shape_manual(values = c(Cont = 1, DKO = 16), labels = condition_labels, name = NULL))
p_expression <- ggplot(target, aes(sample, normalized_count, color = group)) +
  geom_point(aes(shape = group), size = 2.3) +
  geom_vline(xintercept = 3.5, color = '#C2C4CB', linewidth = .35) +
  facet_grid(~gene_name, labeller = as_labeller(target_strip)) +
  scale_x_discrete(labels = sample_number) +
  scale_y_continuous(trans = scales::log1p_trans(), breaks = c(0, 10, 100, 1000, 10000),
    labels = scales::label_comma(), limits = c(0, NA), expand = expansion(mult = c(.07, .12))) +
  animal_scales +
  labs(title = 'Whole-gene RNA abundance', x = NULL, y = 'Normalized counts')

shown_exons <- bind_rows(transmute(filter(allele, targeted), GENE = gene, exon), data.frame(GENE = target_genes, exon = 14))
exon_depth <- semi_join(reference_exons, shown_exons, by = c('GENE', 'exon')) %>%
  inner_join(exonic_depth, by = c('GENE', 'chrom', 'start', 'end', 'strand'), relationship = 'one-to-many')
stopifnot(nrow(exon_depth) == nrow(shown_exons)*length(samples),
  !anyDuplicated(exon_depth[, c('GENE', 'exon', 'sample')]))
export(exon_depth, 'SPIRE_reference_exon_depth', 'source_data')
exon_depth$sample <- factor(exon_depth$sample, samples)
p_exon_depth <- ggplot(exon_depth, aes(factor(exon), depth_per_million, color = group, shape = group, group = sample)) +
  geom_point(size = 1.25, stroke = .36, position = position_dodge(width = .90), show.legend = FALSE) +
  facet_grid(~isoform, scales = 'free_x') +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(.08, .10))) +
  animal_scales +
  labs(title = 'RNA-seq coverage by reference exon', x = 'Exon number', y = 'Mean depth per\nmillion unique reads')

gene_distribution <- count(gene_counts, selected_events, name = 'units') %>% mutate(share = units / sum(units))
gene_direction_colors <- c(direction_colors['down'], both = '#77588A', direction_colors['up'])
gene_directions <- count(gene_counts, selected_events, event_directions, name = 'genes') %>%
  group_by(selected_events) %>% mutate(share = genes / sum(genes),
    event_directions = factor(event_directions, levels = names(gene_direction_colors))) %>% ungroup()
export(gene_distribution, 'SPIRE_selected_event_distribution_gene', 'source_data')
export(gene_directions, 'SPIRE_gene_event_directions', 'source_data')
gene_facets <- c(total = sprintf('All %s genes', scales::comma(nrow(gene_counts))),
  directions = 'Direction within row')
p_burden <- ggplot(mapping = aes(share, factor(selected_events, levels = rev(gene_distribution$selected_events)))) +
  geom_col(data = mutate(gene_distribution, facet = 'total'), fill = '#54515A', width = .62) +
  geom_col(data = mutate(gene_directions, facet = 'directions'), aes(fill = event_directions), width = .62,
    position = position_stack(reverse = TRUE)) +
  geom_text(data = mutate(gene_distribution, facet = 'total'), aes(label = scales::comma(units, accuracy = 1)),
    hjust = -.2, size = 2.35) +
  facet_grid(~factor(facet, levels = names(gene_facets)), scales = 'free_x', labeller = as_labeller(gene_facets)) +
  scale_fill_manual(values = gene_direction_colors,
    limits = names(gene_direction_colors), labels = c('Decreased only', 'Both', 'Increased only'), name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, .25), labels = scales::label_percent(), expand = expansion(mult = c(0, .20))) +
  labs(title = sprintf('%s events in %s named genes',
    scales::comma(sum(gene_counts$selected_events)), scales::comma(nrow(gene_counts))),
    x = 'Share of genes', y = 'Candidate events per gene') +
  theme(panel.grid.major.y = element_blank(), panel.border = element_blank(),
    panel.grid.major.x = element_line(color = '#EEEEEE', linewidth = .25), panel.spacing.x = grid::unit(4, 'mm'))

p_rna <- wrap_elements(full = (p_expression / p_exon_depth + plot_layout(guides = 'collect')) &
  theme(legend.position = 'bottom'))
save_figure(p_allele + p_rna + p_ma + p_volcano + p_burden + event_counts('spire') +
  plot_layout(design = 'AABBBB\nCCCDDD\nEEEFFF', heights = c(1.65, 1.05, 1)),
  'SPIRE_Figure_1', 'Spire1 and Spire2 alleles and the RNA response of double-mutant oocytes', 240)
export(tab(studies[['spire']], 'GC_gradient_EX_event_manifest'), 'S7_EX_GC_profile_events')
export_gc_profile('spire', 'EX')
export_gc_profile('spire', 'IR')
# Compare the same selected host genes under two choices of GC reference.
host_gc <- gc_audit %>% inner_join(spire[, c('EVENT', 'GENE')], by = 'EVENT') %>%
  filter(GENE %in% valid_genes(GENE)) %>%
  group_by(GENE, DATASET) %>% summarise(events = n(), median_gc = median(100*sequence_GC), .groups = 'drop')
matched_gc <- host_gc %>% filter(DATASET != 'ndiff') %>%
  inner_join(host_gc %>% filter(DATASET == 'ndiff') %>%
    transmute(GENE, background_events = events, host_reference = median_gc), by = 'GENE') %>%
  mutate(pooled_reference = median(100*gc_audit$sequence_GC[gc_audit$DATASET == 'ndiff']))
export(matched_gc, 'S7_IR_GC_matched_genes')
reference_features <- data.frame(event_type = c('EX', 'EX', 'IR', 'IR', 'IR'),
  feature = c('UPINTRON_MEDIANLENGTH', 'DOINTRON_MEDIANLENGTH', 'MAXENTSCR_HSAMODEL_5SS', 'UPEXON_GCC', 'INTRON_GCC'),
  multiplier = c(.001, .001, 1, 100, 100))
reference_shifts <- host_pairs %>%
  inner_join(reference_features, by = c('event_type', 'feature')) %>%
  dplyr::rename(pooled_reference = median2, host_reference = host_bg) %>%
  pivot_longer(c(pooled_reference, host_reference), names_to = 'reference', values_to = 'baseline') %>%
  mutate(difference = (value - baseline)*multiplier) %>% group_by(feature, DATASET, reference) %>%
  summarise(genes = n(), shift = median(difference), lower = quantile(difference, .25),
    upper = quantile(difference, .75), .groups = 'drop')
export(reference_shifts, 'SPIRE_feature_reference_comparison', 'source_data')
export(subset(reference_shifts, feature == 'INTRON_GCC', select = -feature),
  'SPIRE_IR_GC_reference_comparison', 'source_data')

feature_colors <- c(ndiff = '#535862', direction_colors[c('down', 'up')])
feature_plot <- function(feature_name, title, multiplier, digits, breaks) {
  x <- subset(feature_summaries, feature == feature_name)
  tests <- subset(feature_tests, feature == feature_name)
  stopifnot(identical(as.character(x$DATASET), names(feature_colors)))
  x$row <- 3:1
  x$label <- sprintf('%.*f', digits, x$median * multiplier)
  q <- tests$p.BH[match(x$DATASET, tests$group1)]
  x$q <- if_else(is.na(q), '—', sub('e-0*', 'e−', sprintf('%.1e', q)))
  labels <- paste0(c('Background', 'Decreased', 'Increased'), '\nn = ', scales::comma(x$n))
  columns <- max(breaks) + diff(range(breaks)) * c(.30, .88)
  stopifnot(all(x$q25 * multiplier >= min(breaks)), all(x$q75 * multiplier <= max(breaks)))
  ggplot(x, aes(y = row, color = DATASET)) +
    annotate('rect', xmin = min(breaks), xmax = max(breaks), ymin = .5, ymax = 3.5, fill = '#F3F4F6') +
    annotate('segment', x = x$median[1]*multiplier, xend = x$median[1]*multiplier,
      y = .5, yend = 3.5, color = '#868A91', linewidth = .32, linetype = 'dotted') +
    geom_segment(aes(x = q25 * multiplier, xend = q75 * multiplier, yend = row), linewidth = .85) +
    geom_point(aes(x = median * multiplier), size = 2.2, shape = 21, fill = 'white', stroke = .8) +
    annotate('text', x = columns, y = 3.8, label = c('Median', 'BH q'), size = 2.5, fontface = 'bold') +
    geom_text(aes(x = columns[1], label = label), size = 2.8, fontface = 'bold') +
    geom_text(aes(x = columns[2], label = q), size = 2.5) +
    scale_color_manual(values = feature_colors, guide = 'none') +
    scale_x_continuous(breaks = breaks, limits = c(min(breaks), max(breaks) + diff(range(breaks))*1.16),
      expand = expansion(mult = c(.025, 0))) +
    scale_y_continuous(breaks = x$row, labels = labels, limits = c(.5, 4), expand = expansion()) +
    labs(title = title, x = NULL, y = NULL) +
    theme(panel.border = element_blank(), panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
      axis.text.y = element_text(size = 7, lineheight = .95), plot.title.position = 'plot',
      plot.title = element_text(size = 8.6, margin = margin(b = 2)), plot.margin = margin(6, 6, 4, 7))
}

splice_context <- function(cassette) {
  exon <- if (cassette) c(.11, .50, .89) else c(.18, .82)
  flank <- c(.30, .70)
  color <- '#69458A'
  ggplot() +
    annotate('segment', x = .04, xend = .96, y = .54, yend = .54, color = '#81838C', linewidth = .38) +
    (if (!cassette) annotate('rect', xmin = .26, xmax = .74, ymin = .47, ymax = .61, fill = '#E5D9ED')) +
    annotate('tile', x = exon, y = .54, width = .16, height = .27,
      fill = if (cassette) c('#B9BBC5', color, '#B9BBC5') else c(color, '#B9BBC5')) +
    (if (cassette) annotate('segment', x = flank - .10, xend = flank + .10, y = .29, yend = .29,
      color = color, linewidth = .53) else annotate('segment', x = .26, xend = .26, y = .27, yend = .44,
      color = color, linewidth = .53)) +
    annotate('text', x = if (cassette) c(.24, .77) else .26, y = .11, size = 2.6, color = color,
      label = if (cassette) c('Upstream', 'Downstream') else '5′ splice site') +
    annotate('text', x = c(.10, .90), y = .81, label = c('5′', '3′'), size = 2.6, color = '#535862') +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() +
    theme(plot.margin = margin(2, 10, 2, 20))
}

feature_pair <- function(title, cassette, first, second) {
  p <- wrap_plots(splice_context(cassette), first, second, ncol = 1, heights = c(.30, 1, 1)) +
    plot_annotation(title = title, theme = publication_theme() +
      theme(plot.title = element_text(size = 10, margin = margin(t = 9, b = 2)), plot.margin = margin(6, 1, 2, 2)))
  wrap_elements(full = p)
}
p_ex_features <- feature_pair('Cassette exon inclusion', TRUE,
  feature_plot('UPINTRON_MEDIANLENGTH', 'Upstream intron length (kb)', .001, 2, seq(0, 8, 2)),
  feature_plot('DOINTRON_MEDIANLENGTH', 'Downstream intron length (kb)', .001, 2, seq(0, 8, 2)))
p_ir_features <- feature_pair('Intron retention', FALSE,
  feature_plot('MAXENTSCR_HSAMODEL_5SS', '5′ splice site · Maximum entropy score', 1, 2, seq(5, 11, 2)),
  feature_plot('UPEXON_GCC', 'Upstream-exon GC (%)', 100, 1, seq(40, 60, 5)))
p_feature_key <- ggplot() +
  annotate('segment', x = .02, xend = .10, y = .5, yend = .5, linewidth = .85, color = feature_colors[1]) +
  annotate('point', x = .06, y = .5, shape = 21, fill = 'white', size = 2.2, stroke = .8, color = feature_colors[1]) +
  annotate('text', x = c(.12, .53, .78), y = .5, hjust = 0, size = 2.8, color = feature_colors,
    label = c('Median and middle 50%', '↓ Decreased use', '↑ Increased use')) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() +
  theme(plot.margin = margin(0, 7, 0, 7))
save_figure(wrap_plots(p_ex_features, rbp_heatmap('spire', 'EX'), p_ir_features, rbp_heatmap('spire', 'IR'),
  wrap_elements(full = p_feature_key, ignore_tag = TRUE), guide_area(),
  design = 'ABB\nCDD\nEEF', widths = c(.43, .28, .29), heights = c(122, 94, 8), guides = 'collect'),
  'SPIRE_Figure_2', 'Splicing features and regional motifs of cassette exons and retained introns', 238)
save_figure(polish(pca_plot('Expression_PCA', ''), 'Expression PCA') +
  polish(pca_plot('Splicing_PCA', ''), 'Splicing PCA') + psi_heatmap('spire') +
  stability_plot('spire') + free(p_division, side = 'l') +
  plot_layout(design = 'AB\nCC\nDD\nEE', heights = c(1, 1.25, .8, 1.05)), 'Figure_S1',
  'Sample variation, event stability and division annotations', 264)
save_figure(feature_distribution('spire', 'EXON_GCC', 'Target-exon GC') +
  feature_distribution('spire', 'EXON_LENGTH', 'Target-exon length') +
  feature_distribution('spire', 'MEDIAN_EXON_NUMBER', 'Exons per transcript') +
  feature_distribution('spire', 'INTRON_GCC', 'Whole-intron GC') +
  feature_distribution('spire', 'INTRON_LENGTH', 'Retained-intron length') +
  feature_distribution('spire', 'INTRON_5SS_20INT10EX_GCC', '5′ splice-site GC (30 nt)',
    'Last 10 nt of exon + first 20 nt of intron') +
  plot_layout(ncol = 3), 'Figure_S2', 'Additional exon and intron features', 138)
target_heatmap <- function(p, title, axis, legend, breaks) {
  p + geom_tile(width = .97, height = .94) +
    geom_hline(yintercept = 3.5, color = '#777777', linewidth = .3) +
    facet_grid(~GENE, scales = 'free_x', space = 'free_x') +
    scale_y_discrete(limits = rev(samples), labels = function(s) sub('_', ' ', sub('SPIRE_', '', s), fixed = TRUE)) +
    scale_fill_gradient(low = '#F0F1F4', high = '#38226D', trans = scales::log1p_trans(),
      limits = c(0, NA), breaks = breaks, name = legend) +
    guides(fill = guide_colorbar(barwidth = grid::unit(32, 'mm'), barheight = grid::unit(2.5, 'mm'))) +
    labs(title = title, x = axis, y = NULL) + heat_theme +
    theme(legend.position = 'bottom', panel.spacing.x = grid::unit(3, 'mm'))
}
p_depth <- target_heatmap(ggplot(exonic_depth, aes(factor(interval), sample, fill = depth_per_million)),
  'RNA-seq coverage across the loci', 'Exonic interval in 5′ to 3′ order', 'Mean depth per million mapped reads',
  c(0, .5, 1, 1.5))
p_support <- target_heatmap(ggplot(exons, aes(EVENT, sample, fill = corrected_total)),
  'VAST-TOOLS exon-event support', 'VAST exon event in 5′ to 3′ order', 'Corrected junction support',
  c(0, 1, 10, 100, 1000)) +
  scale_x_discrete(labels = function(s) sub('MmuEX', '', s, fixed = TRUE)) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
save_figure(p_depth + p_support + plot_layout(ncol = 1, heights = c(1, 1.14)),
  'Figure_S3', 'Exonic read support at the Spire1 and Spire2 loci', 125)
