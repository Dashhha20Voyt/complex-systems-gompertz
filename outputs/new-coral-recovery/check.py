"""Use only two new primary sources. Python 3, requests and pandas."""
from io import StringIO
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).parent
URL = 'https://doi.pangaea.de/10.1594/PANGAEA.947280?format=textfile'
data_path = ROOT / 'PANGAEA.947280.tab'
if not data_path.exists():
    response = requests.get(URL, timeout=30)
    response.raise_for_status()
    data_path.write_bytes(response.content)
frame = pd.read_csv(StringIO(data_path.read_text(encoding='utf-8').split('*/', 1)[1]), sep='\t')
frame = frame.loc[frame.Morphotype.isin(['white', 'orange'])].copy()
step = 'Interval (Time of measurement)'
mort = 'Mortality [%] (dead polyps per branch)'
key = ['Treat', 'Group', 'Repl', 'Morphotype']
assert not frame.duplicated(key + [step]).any()
assert frame.groupby(key)[step].nunique().eq(10).all()
assert frame[mort].between(0, 100).all()
assert frame.loc[frame[step].eq(0), mort].eq(0).all()
final = frame.loc[frame[step].eq(9)].copy()
final['any_loss'] = final[mort].gt(0)
final['all_lost'] = final[mort].eq(100)
summary = final.groupby(['Treat', 'Group']).agg(
    fragments=('Repl', 'size'), any_loss=('any_loss', 'sum'),
    lost_all=('all_lost', 'sum'), max_percent=(mort, 'max'))
print(summary.to_string())
summary.to_csv(ROOT / 'conditions.csv')
print('Full losses across all ten censuses:', int(frame[mort].eq(100).sum()))

# Chuang and Mitarai, doi:10.3389/fmars.2021.609287, Table 2.
# The paper reports survival of the observed cohort across days, but only
# publishes margins of the recovered/degenerate morphotypes.
alive1, degenerate1, alive5, normal5 = 74, 37, 62, 32
print('Day-5 survival:', alive5, '/', alive1)
print('Day-5 normal morphology (starting cohort):', normal5, '/', alive1)
print('Number alive on day 5 from day-1 degenerate group:',
      max(0, degenerate1 - (alive1 - alive5)), 'to', min(degenerate1, alive5))
