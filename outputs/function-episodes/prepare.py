"""Extract reusable inputs from the two public, versioned data releases."""
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

from openpyxl import load_workbook

folder = Path(sys.argv[1])
folder.mkdir(parents=True, exist_ok=True)
files = {
    'tree1.xlsx': 'https://ndownloader.figshare.com/files/66066269',
    'tree3.xlsx': 'https://ndownloader.figshare.com/files/66066275',
    'worm.zip': 'https://cdn.elifesciences.org/articles/26652/elife-26652-fig3-data1-v4.zip',
}
for name, url in files.items():
    path = folder / name
    if not path.exists():
        urllib.request.urlretrieve(url, path)
    print(name, hashlib.sha256(path.read_bytes()).hexdigest())

book = load_workbook(folder / 'tree1.xlsx', read_only=True, data_only=True)
rows = iter(book['Tree_ring_width'].values)
site, tree, core = [next(rows) for _ in range(3)]
starts = [None] * len(core)
ends = [None] * len(core)
for row in rows:
    for i, width in enumerate(row[1:], 1):
        if isinstance(width, (int, float)):
            if starts[i] is None:
                starts[i] = row[0]
            ends[i] = row[0]
with (folder / 'dating.csv').open('w', newline='', encoding='utf-8') as out:
    writer = csv.writer(out)
    writer.writerow(['SiteID', 'TreeID', 'Core', 'first', 'last'])
    writer.writerows(zip(site[1:], tree[1:], core[1:], starts[1:], ends[1:]))
book.close()
book = load_workbook(folder / 'tree3.xlsx', read_only=True, data_only=True)
with (folder / 'events.csv').open('w', newline='', encoding='utf-8') as out:
    csv.writer(out).writerows(book['Supplementary Data 3'].values)
book.close()
