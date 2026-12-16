from pathlib import Path
import numpy as np
import pandas as pd
from lxml import html

OUT=Path(__file__).resolve().parent
def read(name):return pd.read_csv(OUT/(name+'.csv'))

f=pd.read_csv(OUT/'inputs/forest_panel.csv.gz')
assert not f.duplicated(['state','id']).any() and f.groupby('site').arm.nunique().max()==1
dc=f[f.death.eq(1)]
assert (len(f),f.known.sum(),len(dc))==(1184,1127,188)
assert ((~dc.a).sum(),(~dc.union).sum())==(178,173)
ext=dc.cause.isin([30,80])
assert (len(dc[ext]),(ext&~dc.union).sum(),(~ext&~dc.union).sum())==(118,115,58)
assert dc.cause.isna().sum()==0
fv=read('forest_validation')
ok=fv.mortality.notna()
assert (fv.loc[ok,'mortality']>=fv.loc[ok,'mortality_missing_lower']-1e-8).all()
assert (fv.loc[ok,'mortality']<=fv.loc[ok,'mortality_missing_upper']+1e-8).all()
dogs=read('dog_detection')
row=dogs.query("group=='renal_primary' and marker=='creatinine_or_SDMA'").iloc[0]
assert abs((1-row.upper95_one_sided)**int(row.n)-.05)<1e-10
z=pd.read_csv(OUT/'inputs/human_panel.csv.gz')
assert len(z)==2170 and not z.SEQN.duplicated().any()
assert (z.renal<=z.d).all()
q=read('human_transfer').query("threshold==1 and donor==1999 and outcome=='d'").pivot(index='age',columns='method',values='rate')
means=z.query('cycle==1999').groupby('env').WTSCY4YR.sum()
weights=means/means.sum()
for age in range(4):
    observed=z[(z.cycle==2001)&(z.age==age)]
    rate=sum(weights[e]*np.average(g.d,weights=g.WTSCY4YR) for e,g in observed.groupby('env'))
    assert np.isclose(rate,q.observed.loc[age])
v=read('human_uncertainty').set_index('contrast')
for k in range(4):assert np.isclose(q.observed[k],v.loc[f'age{60+5*k}','estimate'])
delta=(abs(q.two_markers-q.observed)-abs(q.one_marker-q.observed)).mean()
assert np.isclose(delta,v.loc['mae_two_minus_one','estimate'])
doc=html.parse(str(OUT/'report.html'))
assert len(doc.xpath('//table'))==2 and doc.xpath('//div[contains(@class,"plotly-graph-div")]')
assert not doc.xpath('//script[@src]')
print('Checked separate sites, event and cause totals, bounds, 10-year standardization, jackknife point estimates and offline report.')
