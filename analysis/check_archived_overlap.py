"""Reconcile the retired overlap panel with every Spire candidate. Write CSV to stdout."""
from collections import Counter
import csv
from io import TextIOWrapper
from zipfile import ZipFile
import sys


def rows(path):
    with open(path, newline='') as source:
        yield from csv.DictReader(source)


selected = {}
for row in rows('data/inputs/spire_fastq/betas_N10_nsim1000/csv/spire_fastq_all_events.csv'):
    delta = float(row['deltapsi'])
    if float(row['FDR']) <= 0.05 and abs(delta) >= 0.10:
        assert row['EVENT'] not in selected
        selected[row['EVENT']] = 'up' if delta > 0 else 'down'

common = {r['EVENT']: r for r in rows('reports/comparison/tables/common_tested_events.csv')}
inside = selected.keys() & common.keys()
shared = {e for e in inside if common[e]['fmn2_selected'] == 'TRUE'}
assert len(common) == 48323 and inside == {e for e, r in common.items() if r['spire_selected'] == 'TRUE'}

release = list(rows('results/SPIRE/tables/S3_SPIRE_selected_with_sensitivity.csv'))
assert len(release) == len(selected) and {r['EVENT']: r['direction'] for r in release} == selected
with ZipFile('legacy/publication_packages.zip') as archive:
    base = 'publication_final_2026-11-03/source_data/'
    with archive.open(base + 'SPIRE_selected_event_counts.csv') as source:
        counts = {(r['event_type'], r['direction']): int(r['n']) for r in csv.DictReader(TextIOWrapper(source))}
    with archive.open(base + 'Convergence_shared_events.csv') as source:
        assert {r['EVENT'] for r in csv.DictReader(TextIOWrapper(source))} == shared
assert Counter((r['event_type'], r['direction']) for r in release) == counts
assert (len(selected) - len(inside), len(inside - shared), len(shared)) == (1449, 87, 11)

out = csv.writer(sys.stdout)
out.writerow(['EVENT', 'GENE', 'event_type', 'direction', 'archived_panel_membership'])
for r in release:
    event = r['EVENT']
    membership = 'outside common tested universe'
    if event in inside:
        membership = 'selected in both' if event in shared else 'selected in Spire only'
    out.writerow([event, r['GENE'], r['event_type'], r['direction'], membership])
