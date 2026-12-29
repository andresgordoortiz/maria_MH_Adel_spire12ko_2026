"""Verify the actual deliverable: hashes, table counts, archives and local links."""
import csv
from bisect import bisect_left, bisect_right
from collections import Counter
import gzip
import hashlib
import math
import re
import shutil
import subprocess
from html.parser import HTMLParser
from pathlib import Path
import sys
import struct
import statistics
import sqlite3
from collections import defaultdict
from xml.etree import ElementTree
import zipfile

root = Path(sys.argv[1] if len(sys.argv) > 1 else 'results/SPIRE')
assert (root / 'PACKAGE_COMPLETE').is_file()
for row in csv.DictReader((root / 'output_checksums.csv').open()):
    path = root / row['file']
    assert path.resolve().is_relative_to(root.resolve())
    with path.open('rb') as handle:
        assert hashlib.file_digest(handle, 'sha256').hexdigest() == row['sha256'], path
    assert path.stat().st_size == int(row['bytes'])
for name in ('Supplementary_tables.zip', 'Figures.zip'):
    with zipfile.ZipFile(root / name) as archive:
        assert archive.testzip() is None
        assert all(not p.startswith('/') and '..' not in Path(p).parts for p in archive.namelist())
with zipfile.ZipFile(root / 'Figures.zip') as archive:
    names = set(archive.namelist())
    legends = {'text/LEGENDS.md'}
    if (root / 'Manuscript.docx').exists():
        legends.add('text/Figure legends.docx')
        with zipfile.ZipFile(root / 'text/Figure legends.docx') as document:
            captions = ''.join(ElementTree.fromstring(document.read('word/document.xml')).itertext())
            assert re.findall(r'Figure (\w+)\.', captions) == ['1', '2', 'S1', 'S2', 'S3']
    assert names == {f'figures/{stem}.{ext}' for stem in ('SPIRE_Figure_1', 'SPIRE_Figure_2',
        'Figure_S1', 'Figure_S2', 'Figure_S3') for ext in ('pdf', 'png')} | legends
    assert all(archive.read(name) == (root / name).read_bytes() for name in names)
for name in ('RESULTS', 'LEGENDS', 'STORY', 'INFERENCE_REVIEW', 'HANDOFF'):
    assert (root / f'text/{name}.md').read_bytes() == Path(f'docs/PUBLICATION_{name}.md').read_bytes()
assert re.findall(r'^## Figure (\w+)\.', (root / 'text/LEGENDS.md').read_text(), re.M) == ['1', '2', 'S1', 'S2', 'S3']
rows = list(csv.DictReader((root / 'tables/S1_SPIRE_samples.csv').open()))
assert [r['sample'] for r in rows] == ['SPIRE_Cont_1', 'SPIRE_Cont_2', 'SPIRE_Cont_7',
                                      'SPIRE_DKO_4', 'SPIRE_DKO_5', 'SPIRE_DKO_6']
assert {r['experimental_unit'] for r in rows} == {'independent biological replicate'}
assert not any('fmn2' in p.name.lower() or 'convergence' in p.name.lower() for p in root.rglob('*'))
rows = list(csv.DictReader((root / 'tables/figure_manifest.csv').open()))
assert len(rows) == 5
assert {r['figure'] for r in rows} == {'SPIRE_Figure_1', 'SPIRE_Figure_2', 'Figure_S1', 'Figure_S2', 'Figure_S3'}
assert {p.stem for p in (root / 'figures').glob('*S*.pdf') if not p.stem.startswith('SPIRE_')} == {'Figure_S1', 'Figure_S2', 'Figure_S3'}
for r in rows:
    with (root / 'figures' / (r['figure'] + '.png')).open('rb') as png:
        assert png.read(8) == b'\x89PNG\r\n\x1a\n'
        png.seek(16)
        size = struct.unpack('>II', png.read(8))
        assert all(abs(actual - float(r[dimension]) * 450 / 25.4) <= 1
                   for actual, dimension in zip(size, ('width_mm', 'height_mm')))
rows = list(csv.DictReader((root / 'source_data/SPIRE_division_event_annotations.csv').open()))
assert len({r['EVENT'] for r in rows}) == 127 and len({r['GENE'] for r in rows}) == 79
assert len({r['GOALL'] for r in rows}) == 4
assert all(r['GENE'] not in ('Spire1', 'Spire2') for r in rows)
division = list(csv.DictReader((root / 'tables/S4_division_selected_splicing.csv').open()))
assert len(division) == 127 and len({r['GENE'] for r in division}) == 79
assert sum(r['loo_same_direction'] == 'TRUE' for r in division) == 116
assert sum(float(r['loo_min_signed_pp']) >= 10 for r in division) == 51
assert sum(r['complete_separation'] == 'TRUE' for r in division) == 43
native = list(csv.DictReader((root / 'tables/S8_RBP_all_motif_pvalues.csv').open()))
eligible = {(r['dataset'], r['type'], r['direction'], r['motif']) for r in native if float(r['pvalue']) <= .05}
native_minima = {}
for r in native:
    if (r['dataset'], r['type'], r['direction'], r['motif']) in eligible:
        key = (r['dataset'], r['type'], r['RBP'], r['direction'], r['region'])
        native_minima[key] = min(native_minima.get(key, 1), float(r['pvalue']))
for study, events, samples in [('SPIRE', 1547, 6)]:
    rows = list(csv.DictReader((root / f'source_data/{study}_clustered_PSI.csv').open()))
    assert len(rows) == events * samples
    assert len({r['EVENT'] for r in rows}) == events
    assert {int(r['row']) for r in rows} == set(range(1, events + 1))
    for kind, labels, regions, bins in [('EX', 30, 8, 68), ('IR', 15, 5, 30)]:
        rows = list(csv.DictReader((root / f'source_data/{study}_RBP_{kind}_heatmap.csv').open()))
        assert len(rows) == labels * regions * 2
        assert len({r['RBP'] for r in rows}) == labels
        assert all(r['position'] == {'down': '1', 'up': '2'}[r['direction']] for r in rows)
        assert {int(r['row']) for r in rows} == set(range(1, labels + 1))
        ranking = {}
        for (dataset, event_type, rbp, direction, region), value in native_minima.items():
            if (dataset, event_type) == (study.lower(), kind):
                ranking[rbp] = max(ranking.get(rbp, 0), -math.log10(max(value, 1e-300)))
        expected_labels = sorted(ranking, key=lambda rbp: (-ranking[rbp], rbp))[:labels]
        assert {r['RBP'] for r in rows} == set(expected_labels)
        assert all('q_BH' not in r and 'log2_OR' not in r for r in rows)
        for r in rows:
            expected_p = native_minima.get((study.lower(), kind, r['RBP'], r['direction'], r['region']), 1)
            assert math.isclose(float(r['pvalue']), expected_p, rel_tol=1e-12, abs_tol=0)
            assert math.isclose(float(r['score']), -math.log10(max(expected_p, 1e-300)), rel_tol=1e-12, abs_tol=1e-14)
        profiles = list(csv.DictReader((root / f'source_data/{study}_GC_{kind}_profiles.csv').open()))
        assert len(profiles) == bins * 3
        assert {r['layout'] for r in profiles} == ({'coarse'} if kind == 'IR' else {'fine'})
        lookup = {(r['category'], r['bin']): r for r in profiles}
        for r in profiles:
            region_bins = {int(p['bin']) for p in profiles if p['region'] == r['region']}
            expected_position = (int(r['bin']) - min(region_bins) + .5)/len(region_bins)
            assert math.isclose(float(r['position']), expected_position, rel_tol=1e-12)
            assert 0 < float(r['position']) < 1 and int(r['n']) >= 2
            assert 0 <= float(r['mean_GC']) <= 100 and float(r['se']) >= 0
        differences = list(csv.DictReader((root / f'source_data/{study}_GC_{kind}_difference.csv').open()))
        assert len(differences) == bins * 2
        for r in differences:
            assert abs(float(r['mean_GC'])) + 1.96*float(r['se']) <= 8
            selected, background = lookup[r['category'], r['bin']], lookup['ndiff', r['bin']]
            assert math.isclose(float(r['mean_GC']), float(selected['mean_GC'])-float(background['mean_GC']), rel_tol=1e-10, abs_tol=1e-12)
            assert math.isclose(float(r['se']), math.hypot(float(selected['se']),float(background['se'])), rel_tol=1e-12)
        if kind == 'IR':
            fine = list(csv.DictReader((root / f'source_data/{study}_GC_IR_fine_reference.csv').open()))
            assert len(fine) == 88*3
    selected = list(csv.DictReader((root / 'tables/S3_SPIRE_selected_with_sensitivity.csv').open()))
    stability = list(csv.DictReader((root / f'source_data/{study}_display_stability.csv').open()))
    assert len(stability) == 8
    assert {r['name'] for r in stability} == {'Same direction', 'At least 10% ΔPSI'}
    for r in stability:
        subset = [event for event in selected if event['event_type'] == r['event_type']]
        expected = statistics.fmean(event['loo_same_direction'] == 'TRUE' if r['name'] == 'Same direction'
                                    else float(event['loo_min_signed_pp']) >= 10 for event in subset)
        assert 0 <= float(r['value']) <= 1 and math.isclose(float(r['value']), expected, rel_tol=1e-12)
def rows_at(name):
    with (root / (name + '.csv')).open() as handle:
        return list(csv.DictReader(handle))


# Reconstruct both positional profiles from the underlying transcript-oriented sequences.
csv.field_size_limit(sys.maxsize)
for kind, feature_type in [('EX', 'efeatures'), ('IR', 'ifeatures')]:
    if kind == 'EX':
        manifest = {r['EVENT']: r['DATASET'] for r in rows_at('tables/S7_EX_GC_profile_events')}
    else:
        manifest = {r['EVENT']: r['DATASET'] for r in rows_at('tables/S7_intron_GC_sequence_audit')
                    if r['in_spatial_profile'] == 'TRUE'}
    gc_bins = defaultdict(list)
    path = Path(f'data/processed/spire_fastq/matt/{kind}/spire_fastq_{kind}_matt_with_{feature_type}.tab')
    with path.open() as source:
        for r in csv.DictReader(source, delimiter='\t'):
            if r['EVENT'] not in manifest:
                continue
            assert manifest.pop(r['EVENT']) == r['DATASET']
            if kind == 'EX':
                regions = ((r['SEQ_UPEXON'][-200:], 8), (r['SEQ_UPINTRON'], 20), (r['SEQ_EXON'], 12),
                           (r['SEQ_DOINTRON'], 20), (r['SEQ_DOEXON'][:200], 8))
            else:
                intron = r['SEQ_INTRON']
                regions = ((r['SEQ_LONGESTUPEXON'][-150:], 6), (intron[:80], 3), (intron[80:-80], 12),
                           (intron[-80:], 3), (r['SEQ_LONGESTDOEXON'][:150], 6))
            offset = 0
            for seq, bins in regions:
                seq = '' if seq in ('', 'NA') else re.sub('[^ACGT]', '', seq.upper())
                size, extra = divmod(len(seq), bins)
                for j in range(bins):
                    start = j*size + min(j, extra)
                    part = seq[start:start + size + (j < extra)]
                    if part:
                        gc_bins[r['DATASET'], offset+j+1].append(100*(part.count('G')+part.count('C')) / len(part))
                offset += bins
    assert not manifest and len(gc_bins) == (68 if kind == 'EX' else 30)*3
    for r in rows_at(f'source_data/SPIRE_GC_{kind}_profiles'):
        values = gc_bins[r['category'], int(r['bin'])]
        assert int(r['n']) == len(values)
        assert math.isclose(float(r['mean_GC']), statistics.fmean(values), rel_tol=1e-12)
        assert math.isclose(float(r['se']), statistics.stdev(values)/math.sqrt(len(values)), rel_tol=1e-12)

# Rebuild the grey volcano bins independently, including zero-rate events below the effect cutoff.
background = Counter()
colored = {}
with (root / 'tables/S3_SPIRE_all_tested_events.csv').open() as source:
    for r in csv.DictReader(source):
        fpr, delta = float(r['FDR']), float(r['deltapsi'])
        if fpr <= .05 and abs(delta) >= .1:
            colored[r['EVENT']] = fpr
        else:
            background[round(100*delta), fpr] += 1
bins = rows_at('source_data/SPIRE_volcano_background')
assert len(bins) == len(background)
assert {(int(r['delta_pp']), float(r['FPR'])): int(r['n']) for r in bins} == background
assert colored.keys() == {r['EVENT'] for r in selected}
assert sum(background.values()) + len(colored) == 287393
assert sum(n for (_, rate), n in background.items() if rate == 0) == 256489
assert sum(f == 0 for f in colored.values()) == 551
for r in bins:
    fpr = float(r['FPR'])
    assert math.isclose(float(r['height']), -math.log10(fpr) if fpr else 3.6, abs_tol=1e-12)

selected_by_event = {r['EVENT']: r for r in selected}
main_counts = {(r['event_type'], r['direction']): int(r['n'])
               for r in rows_at('source_data/SPIRE_selected_event_counts')}
assert main_counts == Counter((r['event_type'], r['direction']) for r in selected)
assert sum(main_counts.values()) == len(selected_by_event) == 1547
# Reconcile both halves of panel E against the event-level source.
gene_events = defaultdict(list)
for row in selected:
    if row['GENE'] not in ('', 'NA', 'NaN', '-'):
        gene_events[row['GENE']].append(row['direction'])
by_gene = {gene: len(directions) for gene, directions in gene_events.items()}
assert len(by_gene) == 1000 and sum(by_gene.values()) == 1541
gene_directions = {gene: 'both' if {'up', 'down'} == set(directions) else directions[0]
                   for gene, directions in gene_events.items()}
assert {r['GENE']: (int(r['selected_events']), r['event_directions'])
        for r in rows_at('tables/S5_SPIRE_selected_events_per_gene')} == {
            gene: (count, gene_directions[gene]) for gene, count in by_gene.items()}
totals = Counter(by_gene.values())
distribution = rows_at('source_data/SPIRE_selected_event_distribution_gene')
assert {int(r['selected_events']): int(r['units']) for r in distribution} == totals
assert all(math.isclose(float(r['share']), int(r['units']) / len(by_gene)) for r in distribution)
by_direction = Counter((count, gene_directions[gene]) for gene, count in by_gene.items())
directions = rows_at('source_data/SPIRE_gene_event_directions')
assert {(int(r['selected_events']), r['event_directions']): int(r['genes']) for r in directions} == by_direction
assert all(math.isclose(float(r['share']), int(r['genes']) / totals[int(r['selected_events'])]) for r in directions)
assert totals[1] == 575 and sum(by_direction[count, 'both'] for count in totals if count > 1) == 350
assert not any(root.glob('tables/S5_SPIRE_*transcript*.csv'))

# Check panel B against the upstream quantification and connect it to panel C.
samples = {r['sample']: r['condition'] for r in rows_at('tables/S1_SPIRE_samples')}
target = rows_at('source_data/SPIRE_target_expression')
assert len(target) == 12 and {(r['gene_name'], r['sample']) for r in target} == {
    (gene, sample) for gene in ('Spire1', 'Spire2') for sample in samples}
normalized = {r['gene_id']: r for r in rows_at('tables/S2_normalized_counts')}
inputs = Path('data/inputs/spire_fastq')
salmon = inputs / 'rnaseq/star_salmon'
target_ids = {r['gene_id'] for r in target}
with (salmon / 'salmon.merged.gene_counts.tsv').open() as handle:
    raw = {r['gene_id']: r for r in csv.DictReader(handle, delimiter='\t') if r['gene_id'] in target_ids}
with (salmon / 'salmon.merged.gene_lengths.tsv').open() as handle:
    lengths = {r['gene_id']: r for r in csv.DictReader(handle, delimiter='\t') if r['gene_id'] in target_ids}
with (inputs / 'dge/other/deseq2/rnaseq/DKO_vs_Cont_SPIRE_DKO.deseq2.sizefactors.tsv').open() as handle:
    size_factors = {r['sample']: float(r['sizeFactor']) for r in csv.DictReader(handle, delimiter='\t')}
factors = {gene: {s: float(lengths[gene][s]) * size_factors[s] for s in samples} for gene in target_ids}
geometric_mean = {gene: statistics.geometric_mean(f.values()) for gene, f in factors.items()}
for r in target:
    sample = r['sample']
    target_id = r['gene_id']
    value = float(r['normalized_count'])
    assert r['group'] == samples[sample]
    assert math.isclose(value, float(normalized[target_id][sample]), rel_tol=1e-12)
    assert math.isclose(value, float(raw[target_id][sample]) / (factors[target_id][sample] / geometric_mean[target_id]),
                        rel_tol=1e-12)
ma = rows_at('source_data/SPIRE_expression_MA')
for r in ma:
    counts = normalized[r['gene_id']]
    assert math.isclose(float(r['baseMean']), statistics.fmean(float(counts[s]) for s in samples), rel_tol=1e-12)
    significant = r['padj'] != 'NA' and float(r['padj']) <= .05
    assert r['direction'] == (('up' if float(r['log2FoldChange']) > 0 else 'down') if significant else 'ndiff')
assert {r['gene_name']: r['direction'] for r in ma if r['gene_name'] in ('Spire1', 'Spire2')} == {
    'Spire1': 'ndiff', 'Spire2': 'down'}
support = defaultdict(dict)
for r in rows_at('tables/S1_target_exon_support'):
    counts = support[r['GENE'], r['EVENT']]
    assert r['sample'] not in counts and r['group'] == samples[r['sample']]
    counts[r['sample']] = float(r['corrected_total'])
bounds = rows_at('tables/S1_Target_exon_support_summary')
assert len(bounds) == len(support) == 19
with (inputs / 'vast/inclusion_tables/spire_fastq_INCLUSION_LEVELS_FULL-mm10.tab').open() as handle:
    expected_counts = {(r['GENE'], r['EVENT']): {
        s: sum(map(float, r[s + '-Q'].rsplit('@', 1)[1].split(','))) for s in samples}
        for r in csv.DictReader(handle, delimiter='\t')
        if r['GENE'] in ('Spire1', 'Spire2') and r['COMPLEX'] in ('S', 'C1', 'C2', 'C3', 'MIC')}
assert support.keys() == expected_counts.keys()
lost = Counter()
for r in bounds:
    values = support.pop((r['GENE'], r['EVENT']))
    assert values.keys() == samples.keys()
    assert all(math.isclose(values[s], expected_counts[r['GENE'], r['EVENT']][s]) for s in samples)
    low = min(values[s] for s in samples if samples[s] == 'Cont')
    high = max(values[s] for s in samples if samples[s] == 'DKO')
    assert (low, high) == (float(r['min_control_support']), float(r['max_DKO_support']))
    assert (low >= 10 > high) == (r['supported_all_controls_lost_all_DKO'] == 'TRUE')
    lost[r['GENE']] += low >= 10 > high
assert lost == {'Spire1': 9, 'Spire2': 6} and not support

transcripts = {r['gene_name']: r['transcript_id'] + '.' + r['transcript_version']
               for r in rows_at('tables/S1_Target_gene_DGE')}
assert transcripts == {'Spire1': 'ENSMUST00000045105.12', 'Spire2': 'ENSMUST00000010298.6'}
reference = {}
with gzip.open('data/reference/gencode.vM10.annotation.gtf.gz', 'rt') as handle:
    annotated_bases = defaultdict(set)
    for line in handle:
        match = re.search(r'gene_name "(Spire[12])";', line)
        if match and '\texon\t' in line:
            chrom, _, _, left, right, _, strand, _, _ = line.split('\t', 8)
            annotated_bases[match[1], chrom, strand].update(range(int(left), int(right) + 1))
            if f'transcript_id "{transcripts[match[1]]}"' in line:
                exon = int(re.search(r'exon_number (\d+);', line)[1])
                reference[match[1], exon] = chrom, strand, left, right
depth = rows_at('tables/S1_target_exonic_depth')
by_interval = {(r['GENE'], r['interval'], r['sample']): r for r in depth}
shown = rows_at('source_data/SPIRE_reference_exon_depth')
assert len(shown) == 48 and {(r['GENE'], int(r['exon']), r['sample']) for r in shown} == {
    (gene, exon, sample) for gene, exons in [('Spire1', [7, 8, 14]), ('Spire2', [4, 5, 6, 7, 14])]
    for exon in exons for sample in samples}
for r in shown:
    gene, exon = r['GENE'], int(r['exon'])
    assert r['transcript'] == transcripts[gene] and r['isoform'] == gene + '-201'
    assert reference[gene, exon] == (r['chrom'], r['strand'], r['start'], r['end'])
    assert by_interval[gene, r['interval'], r['sample']].items() <= r.items()
    if exon != 14:
        assert (int(r['aligned_bases']) == 0) == (r['group'] == 'DKO')
qc_counts = {r['Sample']: int(r['uniquely_mapped']) for r in rows_at('tables/S1_alignment_QC')}
assert Counter(r['GENE'] for r in depth) == {'Spire1': 102, 'Spire2': 90}
for sample in samples:
    observed = defaultdict(set)
    for r in sorted((r for r in depth if r['sample'] == sample), key=lambda r: int(r['interval'])):
        gene = r['GENE'], r['chrom'], r['strand']
        left, right = int(r['start']), int(r['end'])
        bases = range(left, right + 1)
        if observed[gene]:
            assert left > max(observed[gene]) if r['strand'] == '+' else right < min(observed[gene])
        observed[gene].update(bases)
        assert r['group'] == samples[sample] and int(r['uniquely_mapped']) == qc_counts[sample]
        assert float(r['mean_depth']) >= 0 and math.isclose(float(r['mean_depth']), int(r['aligned_bases']) / len(bases))
        assert math.isclose(float(r['depth_per_million']), float(r['mean_depth']) * 1e6 / qc_counts[sample])
    assert observed == annotated_bases
dge_counts = Counter(r['direction'] for r in rows_at('tables/S2_SPIRE_selected_gene_expression'))
assert dge_counts == {'down': 71, 'up': 40}
measurements = list(csv.DictReader((root / 'tables/S7_feature_measurements.csv').open()))
for study in ('SPIRE',):
    features = {'UPINTRON_MEDIANLENGTH', 'DOINTRON_MEDIANLENGTH', 'MEDIAN_EXON_NUMBER', 'MAXENTSCR_HSAMODEL_5SS',
                'INTRON_GCC', 'EXON_GCC', 'INTRON_LENGTH', 'EXON_LENGTH', 'INTRON_5SS_20INT10EX_GCC', 'UPEXON_GCC'}
    for feature in features:
        rows = list(csv.DictReader((root / f'source_data/{study}_{feature}_display_summary.csv').open()))
        assert len(rows) == 3
        for r in rows:
            values = [float(m['value']) for m in measurements
                      if (m['dataset'], m['feature'], m['DATASET']) == (study.lower(), feature, r['DATASET'])]
            assert int(r['n']) == len(values)
            assert math.isclose(float(r['median']), statistics.median(values), rel_tol=1e-12)
            assert math.isclose(float(r['mean']), statistics.fmean(values), rel_tol=1e-12)
            q25, _, q75 = statistics.quantiles(values, n=4, method='inclusive')
            assert math.isclose(float(r['q25']), q25) and math.isclose(float(r['q75']), q75)
# Rebuild matched genes independently from S3 annotations and S7 whole-intron measurements.
gc = {r['EVENT']: (r['DATASET'], 100 * float(r['value'])) for r in measurements if r['feature'] == 'INTRON_GCC'}
pooled = statistics.median(value for direction, value in gc.values() if direction == 'ndiff')
by_host = defaultdict(list)
feature_names = {'UPINTRON_MEDIANLENGTH', 'DOINTRON_MEDIANLENGTH', 'MAXENTSCR_HSAMODEL_5SS',
                 'INTRON_5SS_20INT10EX_GCC', 'UPEXON_GCC', 'INTRON_GCC'}
measured_ids = {r['EVENT'] for r in measurements if r['feature'] in feature_names}
feature_events = {}
with (root / 'tables/S3_SPIRE_all_tested_events.csv').open() as source:
    for r in csv.DictReader(source):
        if r['EVENT'] in measured_ids:
            feature_events[r['EVENT']] = r['GENE'], r['COMPLEX'], abs(float(r['deltapsi']))
        if r['EVENT'] in gc and r['GENE'] not in ('', 'NA', 'NaN'):
            direction, value = gc[r['EVENT']]
            by_host[r['GENE'], direction].append(value)
expected_pairs = {(g, d) for g, d in by_host if d != 'ndiff' and (g, 'ndiff') in by_host}
matched = rows_at('tables/S7_IR_GC_matched_genes')
assert len(matched) == len(expected_pairs) and {(r['GENE'], r['DATASET']) for r in matched} == expected_pairs
diffs = defaultdict(list)
for r in matched:
    g, d = r['GENE'], r['DATASET']
    selected_values, reference_values = by_host[g, d], by_host[g, 'ndiff']
    assert len(selected_values) == int(r['events']) and len(reference_values) == int(r['background_events'])
    center = statistics.median(selected_values)
    assert math.isclose(float(r['median_gc']), center)
    for reference, baseline in [('host_reference', statistics.median(reference_values)), ('pooled_reference', pooled)]:
        assert math.isclose(float(r[reference]), baseline)
        diffs[d, reference].append(center - baseline)
shifts = rows_at('source_data/SPIRE_IR_GC_reference_comparison')
assert len(shifts) == len(diffs) == 4
for r in shifts:
    v = diffs[r['DATASET'], r['reference']]
    lower, middle, upper = statistics.quantiles(v, n=4, method='inclusive')
    assert len(v) == int(r['genes'])
    for field, expected in [('lower', lower), ('shift', middle), ('upper', upper)]:
        assert math.isclose(float(r[field]), expected, rel_tol=1e-10, abs_tol=1e-12)

# Independently reproduce every primary BH family from its nominal P values.
def check_bh(rows, pfield, qfield):
    rows = [r for r in rows if r[pfield] not in ('NA', '') and r[qfield] not in ('NA', '')]
    order = sorted(range(len(rows)), key=lambda i: float(rows[i][pfield]))
    running = 1.0
    for rank in range(len(rows), 0, -1):
        r = rows[order[rank-1]]
        running = min(running, float(r[pfield])*len(rows)/rank)
        assert math.isclose(float(r[qfield]), running, rel_tol=1e-10, abs_tol=1e-14), r


go = list(csv.DictReader((root / 'tables/S6_GO_revised_all_tests.csv').open()))
for study in ('spire',):
    families = []
    for background in ('tested_N10', 'paper_OrgDb'):
        for selection in ('selected', 'consistent', 'separated'):
            family = [r for r in go if (r['dataset'], r['background'], r['selection']) == (study, background, selection)]
            check_bh(family, 'pvalue', 'q_BH')
            families.append({r['ID'] for r in family})
    assert all(f == families[0] for f in families)
    assert all(float(r['q_BH']) > .05 for r in go if (r['dataset'], r['background'], r['selection']) == (study, 'tested_N10', 'selected'))
    motifs = [r for r in csv.DictReader((root / 'tables/S8_RBP_regional_presence_exact_BH.csv').open()) if r['dataset'] == study]
    assert len(motifs) == 5278
    check_bh(motifs, 'pvalue', 'q_BH')
    hits = {(r['RBP'], r['event_type'], r['region'], r['direction']) for r in motifs if float(r['q_BH']) <= .05}
    assert hits == {('PCBP2', 'EX', 'R1', 'up'), ('PPRC1', 'Alt5', 'R5', 'up')}
    matt = [r for r in csv.DictReader((root / 'tables/S7_Matt_all_feature_tests.csv').open()) if r['dataset'] == study]
    check_bh(matt, 'p.value', 'p.BH')
    negatives = [r for r in matt if (r['event_type'], r['feature']) in {
        ('EX', 'EXON_LENGTH'), ('EX', 'EXON_GCC'), ('IR', 'INTRON_LENGTH')}]
    assert len(negatives) == 9 and all(float(r['p.BH']) > .05 for r in negatives)
    background_tests = {(r['event_type'], r['feature'], r['group1']): r for r in matt if r['group2'] == 'ndiff'}
    review = rows_at('tables/S7_Matt_feature_review')
    reviewed = {(r['event_type'], r['feature']): r for r in review}
    assert len(review) == len(reviewed) == 129
    assert reviewed.keys() == {(kind, feature) for kind, feature, _ in background_tests}
    assert review == sorted(review, key=lambda r: (r['event_type'], max(float(r['p.BH_up']), float(r['p.BH_down'])), r['feature']))
    for key, row in reviewed.items():
        for direction in ('up', 'down'):
            test = background_tests[(*key, direction)]
            assert float(row['p.BH_' + direction]) == float(test['p.BH'])
            assert float(row['difference_' + direction]) == float(test['difference'])
            iqr = float(test['background_IQR'])
            scaled = row['scaled_difference_' + direction]
            assert math.isclose(float(scaled), float(test['difference']) / iqr) if iqr > 0 else scaled == 'NA'
    main = {('EX', 'UPINTRON_MEDIANLENGTH'): ('2A', 1), ('EX', 'DOINTRON_MEDIANLENGTH'): ('2A', 1),
            ('IR', 'MAXENTSCR_HSAMODEL_5SS'): ('2C', -1), ('IR', 'UPEXON_GCC'): ('2C', 1)}
    assert {key for key, row in reviewed.items() if row['figure'].startswith('2')} == main.keys()
    plotted = [r for r in rows_at('source_data/Reference_feature_effects') if r['figure'].startswith('2')]
    assert len(plotted) == 8 and len({(r['event_type'], r['feature'], r['group1']) for r in plotted}) == 8
    for row in plotted:
        key = row['event_type'], row['feature']
        panel, sign = main[key]
        assert row['figure'] == reviewed[key]['figure'] == panel
        assert float(row['p.BH']) <= .05 and float(row['scaled_difference']) * sign > 0
        assert row['scaled_difference'] == reviewed[key]['scaled_difference_' + row['group1']]

feature_sensitivity = rows_at('tables/S7_Figure_2_feature_sensitivity')
assert len(feature_sensitivity) == 46
assert {(r['event_type'], r['feature'], r['group1']) for r in feature_sensitivity} == {
    (r['event_type'], r['feature'], direction) for r in review
    if max(float(r['p.BH_up']), float(r['p.BH_down'])) <= .05 for direction in ('up', 'down')}
check_bh(feature_sensitivity, 'p_matched', 'q_matched')
stable_ids = {r['EVENT'] for r in selected if float(r['loo_min_signed_pp']) >= 10}
groups = defaultdict(list)
for row in measurements:
    if row['feature'] in feature_names:
        gene, subtype, delta = feature_events[row['EVENT']]
        key = row['event_type'], row['feature'], row['DATASET']
        groups[key].append((float(row['value']), gene, subtype, delta, row['EVENT']))
reference_multipliers = {'UPINTRON_MEDIANLENGTH': .001, 'DOINTRON_MEDIANLENGTH': .001,
                         'MAXENTSCR_HSAMODEL_5SS': 1, 'UPEXON_GCC': 100, 'INTRON_GCC': 100}
reference_rows = rows_at('source_data/SPIRE_feature_reference_comparison')
references = {(r['feature'], r['DATASET'], r['reference']): r for r in reference_rows}
assert len(reference_rows) == len(references) == 20
for row in feature_sensitivity:
    kind, feature, direction = row['event_type'], row['feature'], row['group1']
    assert row['figure'] == reviewed[kind, feature]['figure']
    if feature not in feature_names:
        continue
    selected_group = groups[kind, feature, direction]
    background_group = groups[kind, feature, 'ndiff']
    ranked = sorted(value for value, *_ in background_group)
    rank_sum = sum((bisect_left(ranked, value) + bisect_right(ranked, value))/2 for value, *_ in selected_group)
    assert math.isclose(float(row['probability_higher']), rank_sum/(len(ranked)*len(selected_group)))
    stable = [value for value, *_, event in selected_group if event in stable_ids]
    assert len(stable) == int(row['stable_n'])
    assert math.isclose(statistics.median(stable), float(row['stable_median']))
    narrow = [value for value, _, _, delta, _ in background_group if delta < .05]
    assert len(narrow) == int(row['near_zero_n'])
    assert math.isclose(statistics.median(narrow), float(row['near_zero_median']))
    if kind == 'EX':
        for group, label in ((selected_group, direction), (background_group, 'ndiff')):
            simple = [value for value, _, subtype, *_ in group if subtype == 'S']
            assert len(simple) == int(row[f'n_simple_{label}'])
            assert math.isclose(statistics.median(simple), float(row[f'median_simple_{label}']))
    hosts = [defaultdict(list), defaultdict(list)]
    for group, host in zip((selected_group, background_group), hosts):
        for value, gene, *_ in group:
            if gene not in ('', 'NA', 'NaN'):
                host[gene].append(value)
    pairs = [(statistics.median(hosts[0][gene]), statistics.median(hosts[1][gene]))
             for gene in hosts[0].keys() & hosts[1].keys()]
    differences = [value - baseline for value, baseline in pairs]
    assert len(differences) == int(row['matched_genes'])
    assert math.isclose(statistics.median(differences), float(row['matched_shift']), abs_tol=1e-12)
    higher = sum(d > 1e-10 for d in differences)
    lower = sum(d < -1e-10 for d in differences)
    p_sign = min(1, 2*sum(math.comb(higher + lower, i) for i in range(min(higher, lower) + 1))/2**(higher + lower))
    assert math.isclose(p_sign, float(row['p_matched']))
    if feature in reference_multipliers:
        multiplier = reference_multipliers[feature]
        pooled_median = statistics.median(ranked)
        pooled_differences = [value - pooled_median for value, _ in pairs]
        for reference, values in [('host_reference', differences), ('pooled_reference', pooled_differences)]:
            reported = references[feature, direction, reference]
            assert int(reported['genes']) == len(values)
            quartiles = statistics.quantiles(values, n=4, method='inclusive')
            for field, expected in zip(('lower', 'shift', 'upper'), quartiles):
                assert math.isclose(float(reported[field]), multiplier * expected, rel_tol=1e-12, abs_tol=1e-12)

if pdf_text := shutil.which('pdftotext'):
    figure1 = subprocess.check_output([pdf_text, '-layout', str(root / 'figures/SPIRE_Figure_1.pdf'), '-'], text=True)
    assert all(s in figure1 for s in ('Spire1-201', 'Spire2-201', '1,547 candidates · 287,393 tested events',
                                     '1,541 map to 1,000 genes · 6 lack a gene symbol'))
    for row in ma:
        if row['gene_name'] in ('Spire1', 'Spire2'):
            assert f"{row['gene_name']} · q = {float(row['padj']):.3g}" in figure1
    figure = root / 'figures/SPIRE_Figure_2.pdf'
    layout = ElementTree.fromstring(subprocess.check_output([pdf_text, '-bbox', str(figure), '-']))
    page, = layout.findall('.//{*}page')
    words = page.findall('{*}word')
    expected_medians = Counter()
    for feature, multiplier, digits in [('UPINTRON_MEDIANLENGTH', .001, 2), ('DOINTRON_MEDIANLENGTH', .001, 2),
                                        ('MAXENTSCR_HSAMODEL_5SS', 1, 2), ('UPEXON_GCC', 100, 1)]:
        for row in rows_at(f'source_data/SPIRE_{feature}_display_summary'):
            expected_medians[f'{float(row["median"]) * multiplier:.{digits}f}'] += 1
    expected_q = Counter(re.sub(r'e-0*', 'e−', f'{float(r["p.BH"]):.1e}')
                         for r in feature_sensitivity if r['figure'] in ('2A', '2C'))
    labels = Counter(word.text for word in words)
    assert not (expected_medians + expected_q) - labels
    assert labels['Decreased'] == labels['Increased'] == 5 and labels['Median'] == 5
    assert 'Maximum entropy score' in ' '.join(word.text for word in words) and not labels['MaxEnt']
    split, = (float(word.attrib['yMin']) for word in words if word.text == 'Retained-intron')
    for kind in ('EX', 'IR'):
        names = [row['RBP'] for row in rows_at(f'source_data/SPIRE_RBP_{kind}_row_order')]
        labels = sorted((float(word.attrib['yMin']), word.text) for word in words
                        if word.text in names and (float(word.attrib['yMin']) < split) == (kind == 'EX'))
        assert Counter(name for _, name in labels) == Counter(names)
        assert min(bottom[0] - top[0] for top, bottom in zip(labels, labels[1:])) >= 8
    supplementary = subprocess.check_output([pdf_text, '-layout', str(root / 'figures/Figure_S2.pdf'), '-'], text=True)
    assert '5′ splice-site GC (30 nt)' in supplementary and supplementary.count('GC (%)') == 3
    assert 'Last 10 nt of exon + first 20 nt of intron' in supplementary
    assert Counter(re.findall(r'q=\S+', supplementary)) == Counter(
        re.sub(r'e-0*', 'e−', f'q={float(r["p.BH"]):.2g}')
        for r in rows_at('source_data/Reference_feature_effects') if r['figure'].startswith('S2'))
    target_exons = subprocess.check_output([pdf_text, '-raw', str(root / 'figures/Figure_S3.pdf'), '-'], text=True)
    assert target_exons.count('Spire1') == target_exons.count('Spire2') == 2
    assert 'RNA-seq coverage across the loci' in target_exons and 'Corrected junction support' in target_exons
    assert all(event.removeprefix('MmuEX') in target_exons for _, event in expected_counts)
    for arrow in ('↓', '↑'):
        heights = [float(w.attrib['yMax']) - float(w.attrib['yMin']) for w in words if w.text == arrow]
        assert sum(height >= 11 for height in heights) == 13

for name, pfield, qfield in [('S2_SPIRE_all_gene_expression', 'pvalue', 'padj'),
                            ('S6_GO_expression_all_tests', 'pvalue', 'q_BH'),
                            ('S6_GO_event_count_matched_themes', 'pvalue', 'q_BH')]:
    check_bh(list(csv.DictReader((root / f'tables/{name}.csv').open())), pfield, qfield)
mapping = list(csv.DictReader((root / 'tables/S6_GO_resolved_symbol_mapping.csv').open()))
assert len({r['SYMBOL'] for r in mapping}) == len(mapping)
assert {r['method'] for r in mapping} == {'direct symbol', 'unique alias'}
aliases = {}
for r in csv.DictReader((root / 'tables/S6_GO_alias_candidates.csv').open()):
    aliases.setdefault(r['SYMBOL'], set()).add(r['ENTREZID'])
assert all(aliases[r['SYMBOL']] == {r['ENTREZID']} for r in mapping if r['method'] == 'unique alias')
union, = csv.DictReader((root / 'tables/S6_spire_division_union_counts.csv').open())
matched_go = rows_at('tables/S6_GO_event_count_matched_themes')
assert len(matched_go) == 9 and all(float(r['q_BH']) > .05 for r in matched_go)
assert int(union['observed']) == 79 and int(union['background_annotated']) == 780
assert math.isclose(float(union['expected_uniform']), 76.3624496899815, rel_tol=1e-12)
# Rebuild every directional query, background and term membership from S2/S3 and the pinned OrgDb.
entrez = {r['SYMBOL']: r['ENTREZID'] for r in mapping}
excluded = {entrez['Spire1'], entrez['Spire2']}
def gene_ids(rows, gene):
    return {entrez[r[gene]] for r in rows if r[gene] in entrez} - excluded

expr = rows_at('tables/S2_SPIRE_all_gene_expression')
expr_bg = gene_ids((r for r in expr if r['padj'] not in ('NA', '')), 'gene_name')
with (root / 'tables/S3_SPIRE_all_tested_events.csv').open() as source:
    splice_bg = gene_ids(csv.DictReader(source), 'GENE')
queries = {}
backgrounds = {}
for assay, rows, field, bg in [('expression', expr, 'gene_name', expr_bg), ('splicing', selected, 'GENE', splice_bg)]:
    for direction in ('up', 'down', 'all'):
        label = assay + '_' + direction
        queries[label] = gene_ids((r for r in rows if r['direction'] in
            (('up', 'down') if direction == 'all' else (direction,))), field)
        backgrounds[label] = bg
joint = expr_bg & splice_bg
queries['joint_either'] = joint & (queries['splicing_all'] | queries['expression_all'])
queries['joint_both'] = queries['splicing_all'] & queries['expression_all']
backgrounds['joint_either'] = backgrounds['joint_both'] = joint
members = rows_at('tables/S6_GO_list_membership')
assert {r['ENTREZID'] for r in members} == expr_bg | splice_bg
summary = {r['list']: r for r in rows_at('tables/S6_GO_list_summary')}
screen = rows_at('tables/S6_GO_list_screen')
check_bh(screen, 'pvalue', 'q_screen')
assert set(queries) == set(summary) == {r['list'] for r in screen}
db = sqlite3.connect('file:analysis/renv/library/org.Mm.eg.db/extdata/org.Mm.eg.sqlite?mode=ro', uri=True)
for ont in ('BP', 'CC', 'MF'):
    terms = defaultdict(set)
    for term, gene in db.execute(f'SELECT go_id, gene_id FROM go_{ont.lower()}_all JOIN genes USING (_id)'):
        terms[term].add(gene)
    annotated = set().union(*terms.values())
    for label, query in queries.items():
        universe = backgrounds[label] & annotated
        q = query & universe
        expected = {k: v & universe for k, v in terms.items() if 10 <= len(v & universe) <= 500}
        observed = [r for r in screen if r['ontology'] == ont and r['list'] == label]
        assert len(observed) == len(expected) and {r['ID'] for r in observed} == set(expected)
        for r in observed:
            term = expected[r['ID']]
            drivers = term & q
            assert int(r['Count']) == len(drivers) and int(r['background_term_genes']) == len(term)
            assert int(r['universe_genes']) == len(universe) and int(r['query_genes']) == len(q)
            assert set(r['geneID'].split('/')) - {''} == drivers
        # Exact integer upper tail for the leading nominal result in every ontology and list.
        r = min(observed, key=lambda r: float(r['pvalue']))
        N, n, K, k = len(universe), len(q), int(r['background_term_genes']), int(r['Count'])
        tail = sum(math.comb(K, j) * math.comb(N-K, n-j) for j in range(k, min(n, K)+1)) / math.comb(N, n)
        assert math.isclose(tail, float(r['pvalue']), rel_tol=1e-10)
db.close()
for label, query in queries.items():
    family = [r for r in screen if r['list'] == label]
    check_bh(family, 'pvalue', 'q_BH')
    assert {r['ENTREZID'] for r in members if r[label] == 'TRUE'} == query
    result = summary[label]
    assert len(query) == int(result['mapped_genes']) and len(family) == int(result['tests'])
    assert sum(float(r['q_screen']) <= .05 for r in family) == int(result['passing_across_lists'])
    assert sum(float(r['q_BH']) <= .05 for r in family) == int(result['passing_within_list'])
    assert min(family, key=lambda r: (float(r['pvalue']), r['ID']))['ID'] == result['ID']
primary = {r['ID']: r for r in go if r['background'] == 'tested_N10' and r['selection'] == 'selected'}
pooled = {r['ID']: r for r in screen if r['list'] == 'splicing_all'}
assert pooled.keys() == primary.keys()
assert all(pooled[k]['pvalue'] == primary[k]['pvalue'] and pooled[k]['q_BH'] == primary[k]['q_BH'] for k in pooled)
rows = list(csv.DictReader((root / 'tables/S7_intron_GC_audit_summary.csv').open()))
assert len(rows) == 3 and all(float(r['max_absolute_disagreement']) < 1e-12 for r in rows)
for path in (root / 'text').glob('*.md'):
    text = path.read_text().lower()
    assert 'convergence' not in text, path
if (root / 'Manuscript.docx').is_file():
    with zipfile.ZipFile(root / 'Manuscript.docx') as word:
        footnotes = word.read('word/footnotes.xml').decode()
        assert 'RT' in footnotes and 'finite-simulation' in footnotes
        assert 'false-discovery rate' in footnotes
        assert 'matched median donor-score shift' in word.read('word/document.xml').decode()


class Links(HTMLParser):
    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key in ('href', 'src') and not value.startswith(('http:', 'https:', '#', 'data:')):
                assert (root / value).is_file(), value


Links().feed((root / 'index.html').read_text())
print('PASS: output integrity, normalized and mean counts, sample/event labels, gene event counts and directions, feature summaries, all BH families, GO mappings/backgrounds, exact motifs, native rMAPS3 heatmap P values, clustering, GC and gallery links.')
