"""Check exact, skipped, retained and strand-specific event matches."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis'))
from publication_transcripts import transcript_matches

events = [
    dict(EVENT=event, GENE='Example', event_type=kind, COORD='chr1:' + locus, FullCO='chr1:' + context)
    for event, kind, locus, context in [
        ('ex', 'EX', '21-25', '10,21-25,31'),
        ('ir', 'IR', '11-30', '1-10=31-40:+'),
        ('donor', 'Alt5', '1-12', '1-10+12,31'),
        ('acceptor', 'Alt3', '31-', '45,31+32-'),
    ]
]
annotation = [
    f'chr1\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_name "{gene}"; transcript_id "{tx}";\n'
    for tx, gene, strand, intervals in [
        ('included', 'Example', '+', [(1, 10), (21, 25), (31, 40)]),
        ('skipped', 'Example', '+', [(1, 10), (31, 40)]),
        ('retained', 'Example', '+', [(1, 40)]),
        ('short', 'Example', '+', [(11, 30)]),
        ('donor2', 'Example', '+', [(1, 12), (31, 40)]),
        ('acceptor1', 'Example', '-', [(21, 31), (45, 50)]),
        ('acceptor2', 'Example', '-', [(21, 32), (45, 50)]),
        ('other', 'Another', '+', [(1, 10), (31, 40)]),
    ]
    for start, end in intervals
]
assert {(event, tx) for event, _, tx in transcript_matches(events, annotation)} == {
    ('ex', 'included'), ('ex', 'skipped'), ('ir', 'skipped'), ('ir', 'retained'),
    ('donor', 'donor2'), ('acceptor', 'acceptor1'),
}
print('PASS: transcript matches respect exon and junction geometry, intron retention, gene and strand.')
