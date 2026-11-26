"""Check the numbers a reader sees against the original SPIRE assay exports."""
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from html.parser import HTMLParser
from pathlib import Path
from statistics import mean, median

story = Path('docs/SPIRE.html')
inputs = Path('data/inputs/spire_fastq')
release = Path('results/SPIRE')


class Report(HTMLParser):
    def __init__(self):
        super().__init__()
        self.words = []

    def handle_data(self, data):
        self.words.extend(data.split())

    def handle_starttag(self, tag, attrs):
        if tag == 'a':
            path = dict(attrs)['href']
            assert (story.parent / path).is_file(), path


report = Report()
report.feed(story.read_text())
prose = ' '.join(report.words)


def printed(value):
    assert value in prose, f'Summary disagrees with source: {value}'


def rows(path, delimiter='\t'):
    with path.open(newline='') as handle:
        yield from csv.DictReader(handle, delimiter=delimiter)


manifest = list(rows(Path('config/spire_fastq.tsv')))
groups = [[r['sample'] for r in manifest if r['condition'] == group] for group in ('Cont', 'DKO')]
assert groups == [['SPIRE_Cont_1', 'SPIRE_Cont_2', 'SPIRE_Cont_7'],
                  ['SPIRE_DKO_4', 'SPIRE_DKO_5', 'SPIRE_DKO_6']]
target = {}
expression = Counter()
directory = inputs / 'dge/tables'
for r in rows(directory / 'differential/rnaseq/DKO_vs_Cont_SPIRE_DKO_deseq2.annotated.tsv'):
    if r['gene_name'] in ('Spire1', 'Spire2'):
        assert r['gene_name'] not in target
        target[r['gene_name']] = r
    if r['padj'] != 'NA' and float(r['padj']) <= .05:
        expression['up' if float(r['log2FoldChange']) > 0 else 'down'] += 1
printed(f'{expression.total()} differentially expressed genes')
printed(f'{expression["down"]} decreased and {expression["up"]} increased')
assert set(target) == {'Spire1', 'Spire2'}
for r in target.values():
    printed(f'shrunken log₂ fold change {float(r["log2FoldChange"]):.2f}'.replace('-', '−'))
    printed(f'BH-adjusted P {float(r["padj"]):.3g}')
counts = {r['gene_id']: r for r in rows(directory / 'processed_abundance/rnaseq/all.normalised_counts.tsv')}
for label, samples in zip(('Control', 'Double mutant'), groups):
    sample_ids = ', '.join(s.rsplit('_', 1)[1] for s in samples)
    values = [' · '.join(f'{float(counts[target[gene]["gene_id"]][s]):,.0f}' for s in samples)
              for gene in ('Spire1', 'Spire2')]
    printed(f'{label} {sample_ids} ' + ' '.join(values))

# VAST corrected inclusion and exclusion counts follow the final @ in each quality field.
loss = defaultdict(dict)
for r in rows(inputs / 'vast/inclusion_tables/spire_fastq_INCLUSION_LEVELS_FULL-mm10.tab'):
    if r['GENE'] in target and r['COMPLEX'] in {'S', 'C1', 'C2', 'C3', 'MIC'}:
        support = {}
        for sample in groups[0] + groups[1]:
            inc, exc = map(Decimal, r[sample + '-Q'].rsplit('@', 1)[1].split(','))
            assert min(inc, exc) >= 0
            support[sample] = inc + exc
        events = loss[r['GENE']]
        assert r['EVENT'] not in events
        events[r['EVENT']] = min(support[s] for s in groups[0]) >= 10 and max(support[s] for s in groups[1]) < 10
counts1, counts2 = (f'{sum(loss[gene].values())} of {len(loss[gene])}' for gene in ('Spire1', 'Spire2'))
printed(f'at {counts1} monitored exon events in Spire1 and {counts2} in Spire2')

directions = Counter()
gene_events = defaultdict(list)
tested = stable = 0
for r in rows(inputs / 'betas_N10_nsim1000/csv/spire_fastq_all_events.csv', ','):
    tested += 1
    delta = float(r['deltapsi'])
    if float(r['FDR']) <= .05 and abs(delta) >= .1:
        sign = 1 if delta > 0 else -1
        direction = 'up' if sign == 1 else 'down'
        directions[direction] += 1
        if r['GENE'] not in ('', 'NA', 'NaN', '-'):
            gene_events[r['GENE']].append(direction)
        ctrl, dko = [[Decimal(r[s]) for s in samples] for samples in groups]
        omissions = [mean(dko) - mean(ctrl[:i] + ctrl[i+1:]) for i in range(len(ctrl))]
        omissions += [mean(dko[:i] + dko[i+1:]) - mean(ctrl) for i in range(len(dko))]
        stable += all(sign * change >= 10 for change in omissions)
printed(f'{directions.total():,} candidate splicing events')
printed(f'{directions["up"]} increased and {directions["down"]} decreased')
printed(f'{tested:,} tested events')
printed(f'omission, {stable} retained')

named = sum(map(len, gene_events.values()))
single = sum(len(events) == 1 for events in gene_events.values())
multiple = len(gene_events) - single
both = sum(set(events) == {'up', 'down'} for events in gene_events.values())
printed(f'{named:,} candidates have a gene symbol, spanning {len(gene_events):,} genes')
printed(f'{single} genes have one candidate event')
printed(f'{multiple} genes with more than one candidate, {both} ({100*both/multiple:.1f}%)')
exon_gc = {r['group1']: float(r['p.BH']) for r in rows(release / 'tables/S7_Matt_all_feature_tests.csv', ',')
           if r['feature'] == 'EXON_GCC' and r['group2'] == 'ndiff'}
printed(f'q = {exon_gc["up"]:.3f} and {exon_gc["down"]:.3f}')

matched = list(rows(release / 'tables/S7_IR_GC_matched_genes.csv', ','))
for direction, label in [('up', 'increased'), ('down', 'decreased')]:
    group = [r for r in matched if r['DATASET'] == direction]
    assert len({r['GENE'] for r in group}) == len(group)
    shifts = [median(float(r['median_gc']) - float(r[field]) for r in group)
              for field in ('pooled_reference', 'host_reference')]
    printed(f'{len(group)} genes with {label} retention')
    printed(f'from {shifts[0]:.2f} to {shifts[1]:.2f}')
screen = list(rows(release / 'tables/S6_GO_list_summary.csv', ','))
assert len(screen) == 8 and all(int(r['passing_across_lists']) == 0 for r in screen)
printed('No Gene Ontology term passed correction across the eight gene lists.')
print('PASS: published sample values, locus support, expression, splicing, sample omissions, GC, GO and evidence links.')
