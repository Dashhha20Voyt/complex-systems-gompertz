"""Retrieve the public input versions used in this analysis."""
import hashlib
import json
import shutil
import urllib.request
import zipfile
from pathlib import Path
import pandas as pd

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1] / 'work'


def fetch(path, url, digest):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        temp = path.with_suffix('.partial')
        req = urllib.request.Request(url, headers={'User-Agent':'ComparativeDemographyResearch/1.0'})
        with urllib.request.urlopen(req, timeout=240) as src, temp.open('wb') as dst:
            shutil.copyfileobj(src, dst)
        with temp.open('rb') as src:
            if hashlib.file_digest(src, 'sha256').hexdigest() != digest:
                raise ValueError(f'Source version differs for {path.name}. See the saved SHA-256.')
        temp.replace(path)
    with path.open('rb') as src:
        assert hashlib.file_digest(src, 'sha256').hexdigest() == digest, path
    return path


if __name__ == '__main__':
    manifest = json.loads((OUT.parent / 'observed-renewal/sources.json').read_text())
    for name in ['OR_TREE.zip','WA_TREE.zip','OR_PLOT.zip','WA_PLOT.zip','species13.csv','mouse12b.zip']:
        fetch(WORK / 'g7src' / name, *manifest[name])
    fetch(WORK / 'function-episodes/worm.zip',
          'https://cdn.elifesciences.org/articles/26652/elife-26652-fig3-data1-v4.zip',
          '6d9c574b6f89edb1f954b5ddcb3349601b71d00d6ddf8c009de246601c31bb1f')
    plant = fetch(WORK / 'data32/plant.zip', 'https://datadryad.org/api/v2/versions/7041/download',
                  '9625ef6ff1c51d5f40f0b83048ba81b2f98a817a3a6dde494dce8a6d1176d21d')
    with zipfile.ZipFile(plant) as archive:
        data = pd.read_csv(archive.open('Size and Physiology Data.csv'), sep='\t', encoding='latin1', na_values=['.','. '])
    data[['Block','Individual','Month','Age','Competition Treatment','# Rosettes','Total Leaf #','Fv/Fm',
          'SPAD','Mortality']].to_csv(plant.with_suffix('.csv'), index=False)
