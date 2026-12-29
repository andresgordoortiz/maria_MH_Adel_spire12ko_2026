"""Package an already completed publication assembly; standard library only."""
import csv
import hashlib
from html import escape
from pathlib import Path
import shutil
import subprocess
import sys
import zipfile


def sha256(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def package(root):
    if not (root / 'COMPLETE').is_file():
        raise ValueError('Publication R assembly must complete before packaging')
    figures = list(csv.DictReader((root / 'tables/figure_manifest.csv').open()))
    if {r['figure'] for r in figures} != {'SPIRE_Figure_1', 'SPIRE_Figure_2', 'Figure_S1', 'Figure_S2', 'Figure_S3'}:
        raise ValueError('Expected two main figures and three supplementary figures')
    for row in figures:
        for extension in ('pdf', 'png'):
            path = root / 'figures' / (row['figure'] + '.' + extension)
            if not path.is_file() or path.stat().st_size < 1000:
                raise ValueError(f'Missing or empty figure: {path}')
    inventory = []
    for path in sorted([*root.glob('tables/*.csv'), *root.glob('source_data/*.csv')]):
        if path.name == 'table_inventory.csv':
            continue
        with path.open(newline='') as handle:
            rows = csv.reader(handle)
            columns = next(rows)
            count = sum(1 for _ in rows)
        inventory.append(dict(file=str(path.relative_to(root)), rows=count,
                              columns=';'.join(columns), sha256=sha256(path)))
    with (root / 'tables/table_inventory.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['file', 'rows', 'columns', 'sha256'])
        writer.writeheader()
        writer.writerows(inventory)
    manuscript = [root / 'text' / (name + '.md') for name in ('RESULTS', 'METHODS', 'LEGENDS', 'TABLES')]
    if not all(path.is_file() for path in [*manuscript, root / 'text/HANDOFF.md']):
        raise ValueError('Incomplete manuscript text or SPIRE handoff; rerun the R assembly')
    legends = [root / 'text/LEGENDS.md']
    pandoc = shutil.which('pandoc')
    if pandoc:
        legends.append(root / 'text/Figure legends.docx')
        subprocess.run([pandoc, str(legends[0]), '-o', str(legends[1])], check=True)
        for extension in ('docx', 'html'):
            subprocess.run([pandoc, '--standalone', '--metadata', 'title=SPIRE RNA analysis',
                            *map(str, manuscript), '-o', str(root / ('Manuscript.' + extension))], check=True)
    for name, paths in (
        ('Supplementary_tables.zip', [*root.glob('tables/*.csv'), *root.glob('source_data/*.csv'),
                                      *root.glob('text/*.md'), root / 'sessionInfo.txt']),
        ('Figures.zip', [*root.glob('figures/*'), *legends]),
    ):
        temporary = root / (name + '.tmp')
        with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for path in sorted(paths):
                archive.write(path, arcname=str(path.relative_to(root)))
        with zipfile.ZipFile(temporary) as archive:
            if archive.testzip() is not None:
                raise ValueError(f'Corrupt archive: {temporary}')
        temporary.replace(root / name)
    page = ['<!doctype html><html lang="en"><meta charset="utf-8">',
            '<meta name="viewport" content="width=device-width,initial-scale=1">',
            '<title>Spire mutant oocytes · Publication figures</title>',
            '<style>body{font:16px/1.5 "Liberation Sans",Arial,sans-serif;color:#28232b;max-width:900px;'
            'margin:2rem auto;padding:0 1rem}h1{border-top:4px solid #6a3d9a;padding-top:1rem}'
            'article,details{border-top:1px solid #cec8d1;margin:2rem 0;padding-top:.6rem}'
            'a{color:#58367c}img{width:100%;height:auto}summary{cursor:pointer;font-weight:bold}</style>',
            '<h1>RNA in Spire1/2 double-mutant oocytes</h1>',
            '<p><a href="Figures.zip">Download the figures and legends</a> · '
            '<a href="text/LEGENDS.md">Figure legends</a> · '
            '<a href="Supplementary_tables.zip">Source data and tables</a></p>']
    if pandoc:
        page.append('<p><a href="text/Figure legends.docx">Editable figure legends</a> · '
                    '<a href="Manuscript.html">Results and methods</a> · '
                    '<a href="Manuscript.docx">Editable manuscript</a></p>')
    for row in figures:
        name = row['figure']
        number = name.split('_')[-1]
        if number == 'S1':
            page.append('<details><summary>Supplementary figures S1–S3</summary>')
        path = 'figures/' + escape(name)
        title = escape(row['title'])
        page.append(f'<article><h2>Figure {number}. {title}</h2>'
                    f'<p><a href="{path}.pdf">Vector PDF</a> · <a href="{path}.png">450 dpi PNG</a></p>'
                    f'<img src="{path}.png" alt="{title}" loading="lazy"></article>')
    page.append('</details><footer><a href="text/TABLES.md">Table guide</a> · '
                '<a href="tables/table_inventory.csv">Data inventory</a> · '
                '<a href="tables/input_checksums.csv">Input checksums</a></footer></html>')
    (root / 'index.html').write_text('\n'.join(page))
    outputs = sorted(p for p in root.rglob('*') if p.is_file() and p.name not in ('output_checksums.csv', 'PACKAGE_COMPLETE'))
    with (root / 'output_checksums.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['file', 'bytes', 'sha256'])
        writer.writerows((str(p.relative_to(root)), p.stat().st_size, sha256(p)) for p in outputs)
    (root / 'PACKAGE_COMPLETE').write_text('Archive integrity and complete output inventory verified.\n')
    print(f'Packaged {len(figures)} figures and {len(inventory)} data files in {root}')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python3 analysis/package_publication.py PUBLICATION_DIRECTORY')
    package(Path(sys.argv[1]))
