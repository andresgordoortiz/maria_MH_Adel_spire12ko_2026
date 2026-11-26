"""Export aligned-base sums for all annotated Spire exon intervals."""

import csv
import gzip
from pathlib import Path
import re
import subprocess
import sys

annotation = Path('data/reference/gencode.vM10.annotation.gtf.gz')
alignment_dir = Path('data/inputs/spire_fastq/rnaseq/star_salmon')
with Path('config/spire_fastq.tsv').open() as manifest:
    samples = [row['sample'] for row in csv.DictReader(manifest, delimiter='\t')]
bams = [alignment_dir / f'{sample}.markdup.sorted.bam' for sample in samples]
with gzip.open(annotation, 'rt') as gtf:
    exons = {'Spire1': set(), 'Spire2': set()}
    for line in gtf:
        match = re.search(r'gene_name "(Spire[12])";', line)
        if match and '\texon\t' in line:
            chrom, _, _, start, end, _, strand, _, _ = line.split('\t', 8)
            exons[match[1]].add((chrom, int(start), int(end), strand))

writer = csv.writer(sys.stdout, lineterminator='\n')
writer.writerow(('GENE', 'chrom', 'start', 'end', 'strand', 'interval', 'sample', 'aligned_bases'))
for gene, intervals in exons.items():
    chrom, = {x[0] for x in intervals}
    strand, = {x[3] for x in intervals}
    # Merge overlapping transcript variants so each exonic base contributes once.
    blocks = []
    for _, start, end, _ in sorted(intervals):
        if blocks and start <= blocks[-1][1]:
            blocks[-1] = (blocks[-1][0], max(blocks[-1][1], end))
        else:
            blocks.append((start, end))
    assert len(blocks) == {'Spire1': 17, 'Spire2': 15}[gene]
    region = f'{chrom.removeprefix("chr")}:{blocks[0][0]}-{blocks[-1][1]}'
    depth = subprocess.check_output(
        ['samtools', 'depth', '-Q', '255', '-G', 'SUPPLEMENTARY', '-r', region, *bams],
        text=True,
    )
    by_position = {int(fields[1]): list(map(int, fields[2:]))
                   for fields in (line.split('\t') for line in depth.splitlines())}
    assert by_position and all(len(values) == len(samples) for values in by_position.values())
    if strand == '-':
        blocks.reverse()
    for interval, (start, end) in enumerate(blocks, 1):
        positions = [by_position[pos] for pos in range(start, end + 1) if pos in by_position]
        for i, sample in enumerate(samples):
            writer.writerow((gene, chrom, start, end, strand, interval, sample, sum(x[i] for x in positions)))
