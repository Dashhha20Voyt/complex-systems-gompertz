"""Reanalyse conifer gas exchange, Alongi et al., PANGAEA.988300, CC-BY 4.0.
Input: official tab-delimited UTF-8 download, format=textfile, path given on CLI.
One plant, one median per analysis window. Different trees contribute at different dates.
"""
import hashlib
import sys
from pathlib import Path
import pandas as pd

out = Path(__file__).resolve().parent
raw = Path(sys.argv[1])
with raw.open(encoding='utf-8') as file:
    for metadata_lines, line in enumerate(file,1):
        if line.strip() == '*/':
            break
    header = file.readline().strip().split('\t')
fields = {'net_photosynthesis':next(c for c in header if c.startswith('Photosynth flux')),
          'stomatal_conductance':next(c for c in header if c.startswith('gs ['))}
data = pd.read_csv(raw, sep='\t', skiprows=metadata_lines,
                   usecols=['ID','Treat','Compartment','Date/Time','VPD [kPa]',*fields.values()])
time = pd.to_datetime(data['Date/Time'],utc=True).dt.tz_convert('Europe/Berlin')
day = (time.dt.tz_localize(None).dt.normalize()-pd.Timestamp('2023-07-04')).dt.days
use = data.Compartment.eq('Branch') & time.dt.hour.between(9,13)
data = data.assign(day=day).loc[use]
windows = [('end_drought',-3,-1),('week_2',8,14),('week_4',22,28)]
daily_vpd = data.groupby(['ID','Treat','day'])['VPD [kPa]'].median().reset_index()
climate = []
for window,low,high in windows:
    d = daily_vpd.loc[daily_vpd.day.between(low,high)].groupby(['ID','Treat'])['VPD [kPa]'].median()
    climate.append(d.groupby('Treat').median().rename('VPD_kPa').reset_index().assign(window=window))
pd.concat(climate,ignore_index=True).to_csv(out/'chamber_environment.csv',index=False)
# Check whether control, mild and severe treatments have observations of comparable
# daytime atmospheric demand. Each cell needs two different trees per treatment.
vpd = data.loc[data['VPD [kPa]'].ge(0)].copy()
vpd['vpd_bin'] = (vpd['VPD [kPa]']/.5).floordiv(1)
vpd_cells = vpd.groupby(['day','vpd_bin','Treat','ID'])[fields['net_photosynthesis']].median()
vpd_cells = vpd_cells.groupby(['day','vpd_bin','Treat']).agg(['median','count']).unstack('Treat')
eligible = vpd_cells['count'].ge(2).all(axis=1) & vpd_cells['median','Control'].gt(0)
support = []
for window,low,high in windows:
    w = vpd_cells[eligible & vpd_cells.index.get_level_values('day').isin(range(low,high+1))]
    entry = dict(window=window,eligible_day_bins=len(w),covered_days=w.index.get_level_values('day').nunique())
    for arm in ['Mild','Severe']:
        ratio = w['median',arm]/w['median','Control']
        entry[arm+'_relative'] = ratio.groupby('day').median().median()
    support.append(entry)
pd.DataFrame(support).to_csv(out/'same_day_vpd_overlap.csv',index=False)
parts = []
for name,column in fields.items():
    daily = data.groupby(['ID','Treat','day'])[column].agg(['median','count']).reset_index()
    daily = daily[daily['count']>=3].copy()
    ctl = daily.loc[daily.Treat.eq('Control')].groupby('day')['median'].agg(['median','count'])
    med = ctl['median'].where(ctl['count'].ge(3) & ctl['median'].gt(0))
    daily['relative'] = daily['median']/daily.day.map(med)
    for window,low,high in windows:
        selected = daily.loc[daily.day.between(low,high)]
        res = selected.groupby(['ID','Treat']).relative.agg(['median','count']).reset_index()
        res = res[res['count']>=3].rename(columns={'median':'relative','count':'days'})
        parts.append(res.assign(metric=name,window=window))
trees = pd.concat(parts,ignore_index=True)
trees.to_csv(out/'recovery_individual.csv',index=False)
summary = trees.groupby(['metric','window','Treat']).relative.agg(
    n='count',median='median',minimum='min',maximum='max',
    at_least_70=lambda x: int((x>=.7).sum()),at_least_80=lambda x: int((x>=.8).sum()),
    at_least_90=lambda x: int((x>=.9).sum())).reset_index()
summary.to_csv(out/'recovery.csv',index=False)
print('input SHA256',hashlib.sha256(raw.read_bytes()).hexdigest())
print(summary.loc[summary.Treat.ne('Control'),['metric','window','Treat','n','median','at_least_80']].round(3).to_string(index=False))
