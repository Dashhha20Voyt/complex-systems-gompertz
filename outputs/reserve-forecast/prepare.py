"""python prepare.py RAW_FOLDER CACHE_FOLDER  (numpy, pandas, openpyxl)"""
import hashlib
import sys
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import pandas as pd
from openpyxl import load_workbook


SOURCE = 'Pinus fenzeliana subsp. kwangtungensis'
TARGET = 'Tsuga dumosa'
raw, cache = map(Path, sys.argv[1:3])
raw.mkdir(exist_ok=True, parents=True)
cache.mkdir(exist_ok=True, parents=True)
inputs = [('tree1.xlsx', '66066269', 'c32a789a66a4c0e4cb8722d831b405c70404dc3df8338b0a589fc10b5ff2b088'),
          ('tree3.xlsx', '66066275', 'e4d712ec01b4411f62decc02aca5881d633a91ff73fab5926099e514b141c19f')]
for name, fid, sha in inputs:
    if not (raw/name).exists():
        urlretrieve('https://ndownloader.figshare.com/files/'+fid, raw/name)
    assert hashlib.sha256((raw/name).read_bytes()).hexdigest() == sha

book = load_workbook(raw/'tree3.xlsx', read_only=True, data_only=True)
rows = iter(book['Supplementary Data 3'].values)
header = next(rows)
idx = [header.index(s) for s in ['SiteID','TreeID','Species','HabitatType','Type','Year']]
metadata = set()
calendar = set()
for row in rows:
    site, tree, species, habitat, kind, event = [row[i] for i in idx]
    if species in (SOURCE, TARGET):
        metadata.add((site, tree, species, habitat))
    if kind == 'Short' and event not in (None,'NA',''):
        calendar.add((site, int(event)))
book.close()

book = load_workbook(raw/'tree1.xlsx', read_only=True, data_only=True)
rows = iter(book['Tree_ring_width'].values)
sites, trees, cores = [next(rows)[1:] for _ in range(3)]
raw_rows = list(rows)
book.close()
years = np.array([int(row[0]) for row in raw_rows])
assert (np.diff(years)==1).all()
widths = np.array([[v if isinstance(v,(int,float)) else np.nan for v in row[1:]]
                   for row in raw_rows], dtype=float)
assert np.nanmin(widths)>=0
positions = pd.DataFrame({'site':sites, 'tree':trees, 'core':cores})
lookup = pd.DataFrame(sorted(metadata), columns=['site','tree','species','habitat'])
assert not lookup.duplicated(['site','tree']).any()
records=[]
flow=[]
for site,tree,species,habitat in lookup.itertuples(index=False,name=None):
    indices=positions.index[(positions.site==site)&(positions.tree==tree)]
    if not len(indices) or positions.loc[indices,'core'].duplicated().any():
        continue
    panel=widths[:,indices]
    valid=np.flatnonzero(np.isfinite(panel).any(axis=1))
    if not len(valid):
        continue
    first_year=years[valid[0]]
    for event in sorted(y for s,y in calendar if s==site):
        t=event-years[0]
        if t<4 or t+3>=len(years):
            continue
        eligible=np.isfinite(panel[t-4:t+1]).all(axis=0)
        if not eligible.any():
            continue
        # Fixed cores for all visits; an absent core produces a missing outcome.
        series=panel[t-4:t+4,eligible].mean(axis=1)
        base=series[:4].mean()
        if base<=0:
            continue
        x=series/base
        flow.append({'species':species,'site':site,'tree':tree,'event':event,
                     'in_band':.5<x[4]<.9})
        if not .5<x[4]<.9:
            continue
        tree_key=site+'/'+tree
        h=hashlib.sha256(('reserve-a1/'+tree_key).encode()).hexdigest()
        part='transfer' if species==TARGET else ('holdout' if int(h,16)%3==0 else 'train')
        assert habitat in ['KF','TKF','NF']
        record=dict(id=tree_key,site=site,tree=tree,species=species,year=event,
                    age=int(event-first_year+1),env='nonkarst' if habitat=='NF' else 'karst',
                    part=part,cores=int(eligible.sum()))
        record.update(dict(zip(['pre4','pre3','pre2','pre1','x','y1','y2','y3'],x)))
        records.append(record)
        break
a=pd.DataFrame(records)
assert a.id.is_unique and a.age.ge(5).all()
assert np.allclose(a[['pre4','pre3','pre2','pre1']].mean(axis=1),1)
y=['y1','y2','y3']
a[a.part.eq('train')].to_csv(cache/'train.csv',index=False)
a[~a.part.eq('train')].drop(columns=y).to_csv(cache/'predictors.csv',index=False)
a[~a.part.eq('train')][['id']+y].to_csv(cache/'outcomes.csv',index=False)
pd.DataFrame(flow).to_csv(cache/'screen.csv',index=False)
print(a.groupby(['part','env']).size().to_string())
