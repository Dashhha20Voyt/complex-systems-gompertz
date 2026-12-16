"""One-year descriptive risks from Baden et al., https://doi.org/10.5061/dryad.8sf7m0cj3.

Age is measured at interval start. Each site's two age groups get the same
weight. Years are separate observations on the same population. No fitted model.
Run with Python 3; only PL_TRA.csv from the authors' archive is needed.
"""

import csv
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import mean

counts = defaultdict(Counter)
missing = Counter()
seen = set()
with Path(__file__).with_name('PL_TRA.csv').open(newline='') as source:
    for row in csv.DictReader(source):
        year = row['Yr3TS']
        key = (year, row['fID3T'])
        assert key not in seen
        seen.add(key)
        if row['Sur3T'] not in {'1', '0'} or row['AgebT'] == 'NA':
            missing[year] += 1
            continue
        age = int(row['AgebT'])
        if age < 1:
            continue
        group = 'young' if age <= 2 else 'older'
        cell = counts[year, row['Plot3T']]
        cell[group] += 1
        cell[group + '_deaths'] += int(row['Sur3T'] == '0')

print('year,plots,young_n,old_n,young_risk,old_risk,old_minus_young_pp,missing_age_or_outcome')
for year in sorted({year for year, plot in counts}):
    sites = [cell for (y, _), cell in counts.items()
             if y == year and cell['young'] and cell['older']]
    young, older = [mean(Fraction(cell[group + '_deaths'], cell[group])
                         for cell in sites) for group in ('young', 'older')]
    print(year, len(sites), sum(c['young'] for c in sites),
          sum(c['older'] for c in sites), round(float(young), 4),
          round(float(older), 4), round(100 * float(older - young), 2),
          missing[year], sep=',')
