"""Map selected VAST events to compatible reference transcript structures."""
import csv
import gzip
import re
import sys
from collections import defaultdict
from itertools import pairwise


def positions(field):
    return tuple(map(int, re.findall(r'\d+', field)))


def event_features(row):
    """Return strand, exact exon or spanning interval, and exon-boundary junctions."""
    chrom, coord = row['COORD'].split(':')
    full_chrom, full = row['FullCO'].split(':', 1)
    assert chrom == full_chrom, row['EVENT']
    kind = row['event_type']
    if kind == 'IR':
        start, end = positions(coord)
        strand = full.rsplit(':', 1)[1]
        assert strand in ('+', '-') and 1 < start <= end, row['EVENT']
        # A retained form must cover the intron and one base of each flanking exon.
        return chrom, strand, None, (start - 1, end + 1), {(start - 1, end + 1)}
    if kind == 'EX':
        left, _, right = full.split(',')
        upstream, downstream = positions(left), positions(right)
        strands = {'+' if a < b else '-' for a in upstream for b in downstream if a != b}
        start, end = positions(coord)
        assert len(strands) == 1 and 0 < start <= end, row['EVENT']
        junctions = {tuple(sorted((a, b))) for a in upstream for b in downstream
                     if min(a, b) < start <= end < max(a, b)}
        return chrom, strands.pop(), (start, end), None, junctions
    assert kind in ('Alt5', 'Alt3'), row['EVENT']
    upstream, downstream = full.split(',')
    alternate, fixed = (upstream, downstream) if kind == 'Alt5' else (downstream, upstream)
    variable = next(field for field in alternate.split('-') if '+' in field)
    site, = set(positions(variable)).intersection(positions(coord))
    anchor, = positions(fixed)
    donor, acceptor = (site, anchor) if kind == 'Alt5' else (anchor, site)
    assert donor != acceptor, row['EVENT']
    return chrom, '+' if donor < acceptor else '-', None, None, {tuple(sorted((donor, acceptor)))}


def transcript_matches(events, annotation):
    queries = defaultdict(list)
    for row in events:
        chrom, strand, exon, spanning, junctions = event_features(row)
        queries[row['GENE'], chrom, strand].append((row['EVENT'], exon, spanning, junctions))
    names = {gene for gene, _, _ in queries}
    exons = defaultdict(set)
    for line in annotation:
        if line.startswith('#'):
            continue
        chrom, _, feature, start, end, _, strand, _, attrs = line.rstrip('\n').split('\t')
        if feature != 'exon':
            continue
        gene = attrs.split('gene_name "', 1)[1].split('"', 1)[0]
        if gene in names and (gene, chrom, strand) in queries:
            transcript = attrs.split('transcript_id "', 1)[1].split('"', 1)[0]
            exons[gene, chrom, strand, transcript].add((int(start), int(end)))
    for (gene, chrom, strand, transcript), intervals in sorted(exons.items()):
        introns = {(a[1], b[0]) for a, b in pairwise(sorted(intervals)) if a[1] + 1 < b[0]}
        for event, exon, spanning, junctions in queries[gene, chrom, strand]:
            if exon in intervals or junctions & introns or (
                spanning and any(a <= spanning[0] and b >= spanning[1] for a, b in intervals)
            ):
                yield event, gene, transcript


if __name__ == '__main__':
    selected, gtf, output = sys.argv[1:]
    with open(selected, newline='') as source, gzip.open(gtf, 'rt') as annotation, open(output, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['EVENT', 'GENE', 'transcript_id'])
        writer.writerows(transcript_matches(csv.DictReader(source), annotation))
