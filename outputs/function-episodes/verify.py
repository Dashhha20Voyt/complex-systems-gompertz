"""Independent raw-to-count checks for N2 and checks on the two result tables."""
import hashlib
import sys
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

raw, result = map(Path, sys.argv[1:3])
hashes={'tree1.xlsx':'c32a789a66a4c0e4cb8722d831b405c70404dc3df8338b0a589fc10b5ff2b088',
        'tree3.xlsx':'e4d712ec01b4411f62decc02aca5881d633a91ff73fab5926099e514b141c19f',
        'worm.zip':'6d9c574b6f89edb1f954b5ddcb3349601b71d00d6ddf8c009de246601c31bb1f'}
for file,expected in hashes.items():
    assert hashlib.sha256((raw/file).read_bytes()).hexdigest()==expected
with zipfile.ZipFile(raw/'worm.zip') as archive:
    x=pd.read_csv(archive.open('SourceData_Figure3/StimulatedLocomotion/StimulatedLocomotion_N2.csv'),
                  header=None,index_col=0)
base=x.loc[2:4].median()
counts=pd.read_csv(result/'counts.csv').set_index(['sample','group'])
timing=pd.read_csv(result/'timing.csv')
for age,group in [(6,'early'),(14,'late')]:
    t=x.loc[age:age+4].div(base,axis=1)
    low=t.columns[t.iloc[0].lt(.5)]
    restored=t.loc[age+.5:age+2,low].ge(.8)
    back=restored.columns[restored.any()]
    repeat=sum(t.loc[time+.5:time+2,i].lt(.5).any()
               for i,time in restored[back].idxmax().items())
    row=counts.loc['worm',group]
    assert [t.iloc[0].count(),len(low),len(back),repeat]==[row.n,row.low,row.recovered,row.recurrence]
for row in counts.itertuples():
    assert row.recurrence<=row.recurrence_known<=row.recovered<=row.recovery_known<=row.low<=row.n
    assert row.clusters<=row.individuals<=row.n
for sample,group in [('forest','early'),('forest','late'),('worm','early'),('worm','late')]:
    t=timing[(timing['sample']==sample)&(timing['group']==group)].sort_values('elapsed')
    r=counts.loc[sample,group]
    assert t.returned_by.is_monotonic_increasing and t.returned_by.iloc[-1]==r.recovered
    assert t.unknown.iloc[-1]==r.low-r.recovery_known
contrasts=pd.read_csv(result/'contrasts.csv')
assert contrasts.difference_late_minus_early.between(contrasts.bootstrap_lo,contrasts.bootstrap_hi).all()
assert counts.loc['forest','early'].n+counts.loc['forest','late'].n==1610
assert counts.loc['worm','early'].recovered==38 and counts.loc['worm','late'].recovered==31
environment=pd.read_csv(result/'environment.csv')
observed=pd.read_csv(raw/'events.csv').dropna(subset=['Year'])
keys=['SiteID','Year','Type']
assert set(environment[keys].itertuples(index=False,name=None))==set(observed[keys].itertuples(index=False,name=None))
assert not environment.duplicated(keys).any()
assert environment.SiteID.nunique()==39 and environment.Type.value_counts().to_dict()=={'Short':95,'Prolonged':61}
assert environment[environment.Type.eq('Short')].duration_years.eq(1).all()
assert environment[environment.Type.eq('Prolonged')].duration_years.between(2,3).all()
assert list(environment.loc[environment.spei_min.lt(environment.spei_max),['SiteID','Year']].itertuples(index=False,name=None))==[('R1','1960')]
print('OK: source hashes, environment register, N2 episode counts, timing, denominators, and contrast intervals.')
