"""Download inputs when absent; the earlier study's downloader covers the core."""
from pathlib import Path
import json
import runpy
import sys

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
prior_dir=OUT.parent/'three-criteria'
sys.path.insert(0,str(prior_dir))
from inputs import fetch

if __name__=='__main__':
    runpy.run_path(str(prior_dir/'inputs.py'),run_name='__main__')
    sources=json.loads((OUT.parent/'biological-validation/geography_sources.json').read_text())
    for st in ['ID','MT','CO','UT','WY']:
        for table in ['TREE','PLOT']:
            name=f'{st}_{table}.zip'
            fetch(ROOT/'work/g7src'/name,*sources[name])
    fetch(ROOT/'work/data28/all_spans.csv.gz',
          'https://raw.githubusercontent.com/nstroustrup/2022_hierarchical_process_model/ce9208276dc2fdaad860911da74a393b44d459ad/data/all_spans.csv.gz',
          '628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f')
