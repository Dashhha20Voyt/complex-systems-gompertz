"""External climate as a separate exposure. Hold out entire inventory plots."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd

src,out=map(Path,sys.argv[1:3])
d=pd.read_csv(out/'tree_panel.csv.gz',dtype={'site':str,'tree':str})
county=pd.read_csv(src/'county-to-climdivs.txt',skiprows=3,sep=r'\s+',dtype=str)
county=county.set_index('POSTAL_FIPS_ID').CLIMDIV_ID.to_dict()
climate={}
for row in next(src.glob('climdiv-pdsidv-v*')).read_text().splitlines():
    fields=row.split()
    if len(fields)!=13:
        continue
    division=fields[0][:4]
    year=int(fields[0][-4:])
    if 1990<=year<=2026:
        climate.update({(division,year*12+i):float(v) for i,v in enumerate(fields[1:]) if float(v)>-90})
def periods(row):
    s,_,c,_=row.site.split('-')
    division=county.get(f'{int(s):02}{int(c):03}')
    if division is None:
        return None,np.nan,np.nan
    # Only complete months strictly between the field visits.
    months=np.floor(np.array([row.year,row.year1,row.year2])*12+1e-6).astype(int)
    frac=[]
    for a,b in zip(months,months[1:]):
        v=[climate[(division,m)] for m in range(a+1,b)]
        frac.append(np.mean(np.array(v)<=-2))
    return division,*frac
env=d[['site','year','year1','year2']].drop_duplicates().copy()
env[['division','frac1','frac2']]=[periods(r) for r in env.itertuples()]
d=d.merge(env,validate='m:1')
d['dry1']=d.frac1.ge(.25)
d['dry2']=d.frac2.ge(.25)
for col,source in [('dry1','frac1'),('dry2','frac2')]:
    d[col]=d[col].astype('boolean').mask(d[source].isna())
d['held']=d.site.map(lambda s:hashlib.sha256(s.encode()).digest()[0]%2)
d['new']=d['first'].eq('break')
d['dead1']=d['first'].eq('dead')
d['unk1']=d['first'].eq('unknown')
d['dead2']=d['last'].eq('dead')
d['unk2']=d['last'].eq('unknown')
d['known_natural2']=d.dead2 & d.AGENTCDc.isin([10,20,30,40,50,60])
d['human2']=d.dead2 & d.AGENTCDc.eq(80)
d['unknown_agent2']=d.dead2 & ~d.known_natural2 & ~d.human2
d['n']=1
g=['state','SPCD','ageband','dry1','dry2']
d.groupby(g)[['n','new','dead1','unk1']].sum().to_csv(out/'tree_incidence_strata.csv')
new=d[d.new]
new.groupby(g)[['n','dead2','known_natural2','human2','unknown_agent2','unk2','restored']].sum().to_csv(out/'tree_after_break.csv')
deaths=new[new.dead2].copy()
deaths['earliest_d']=np.maximum(deaths.year1,deaths.MORTYRc)
deaths['latest_d']=np.minimum(deaths.year2,deaths.MORTYRc+1)
valid=deaths.earliest_d.lt(deaths.latest_d)
deaths['lag_low']=np.where(valid,deaths.earliest_d-deaths.year1,0)
deaths['lag_high']=np.where(valid,deaths.latest_d-deaths.year,deaths.year2-deaths.year)
deaths[['tree','state','SPCD','ageband','AGENTCDc','MORTYRc','lag_low','lag_high']].to_csv(out/'tree_lag_bounds.csv',index=False)
print('tree events',len(d), d.groupby('ageband')[['n','new','dead1','unk1']].sum().to_string())
print('postbreak',new[['n','dead2','unk2','restored','known_natural2','human2','unknown_agent2']].sum().to_dict(),
      'death-year intersects visits',valid.sum(), 'median bounds',deaths[['lag_low','lag_high']].median().to_dict())
# At visit 2 ask how much of next-visit mortality a known new break predicts.
# Compare held-out living, measurable trees at visit 2. Bound missing outcomes.
at=d[d['first'].isin(['break','intact']) & d.division.notna()].copy()
print('no mapped climate',d.division.isna().sum())
train=at[at.held.eq(0)&at.new]
don=train.groupby(g)[['n','known_natural2','unk2','unknown_agent2']].sum()
don['q_low']=don.known_natural2/don.n
don['q_high']=(don.known_natural2+don.unk2+don.unknown_agent2)/don.n
test=at[at.held.eq(1)].groupby(g)[['n','new','dead2','known_natural2','unk2','unknown_agent2']].sum()
path=at[at.held.eq(1)&at.new].groupby(g).known_natural2.sum()
test['observed_path']=path.reindex(test.index,fill_value=0)
v=test.join(don[['q_low','q_high']])
v['p_low']=v.new*v.q_low
v['p_high']=v.new*v.q_high
v.to_csv(out/'tree_heldout.csv')
h=v.dropna()
print('heldout living supported / total',h.n.sum(),v.n.sum(),'forecast bounds and recorded nonhuman',
      h[['p_low','p_high','known_natural2','unk2','unknown_agent2']].sum().to_dict())
print('test no support with new',v[v.q_low.isna()].new.sum())
print('observed path on support',h.observed_path.sum())
# Use the same mix of states and both weather indicators when comparing ages.
# The two extreme age bands must both have test trees and donors with a break.
rows=[]
contrasts=[]
rng=np.random.default_rng(20261211)
for species in [122,202]:
    a=h.xs(species,level='SPCD')
    low=a.xs('1-49',level='ageband')
    high=a.xs('150+',level='ageband')
    ix=low.index.intersection(high.index)
    if not len(ix):
        continue
    for band,cell in [('1-49',low.loc[ix]),('150+',high.loc[ix])]:
        rows.append(dict(species=species,age=band,cells=len(ix),n=cell.n.sum(),
              forecast_lower=(cell.p_low/cell.n).mean(),forecast_upper=(cell.p_high/cell.n).mean(),
              observed_lower=(cell.known_natural2/cell.n).mean(),
              observed_upper=((cell.known_natural2+cell.unk2+cell.unknown_agent2)/cell.n).mean()))
    eligible=at[(at.held==1)&(at.SPCD==species)&at.ageband.isin(['1-49','150+'])].copy()
    strata=['state','dry1','dry2']
    eligible=eligible.set_index(strata).loc[ix].reset_index()
    groups=eligible.groupby(['ageband',*strata,'site'])[['n','known_natural2','unk2','unknown_agent2']].sum().reset_index()
    sites=pd.Index(groups.site.unique())
    weights=rng.poisson(1,(2000,len(sites)))
    bounds={}
    for band in ['1-49','150+']:
        means=[]
        for key in ix:
            sub=groups[groups.ageband.eq(band)].set_index(strata).loc[[key]]
            w=weights[:,sites.get_indexer(sub.site)]
            denom=w@sub.n.to_numpy()
            denom=np.where(denom>0,denom,np.nan)
            lo=(w@sub.known_natural2.to_numpy())/denom
            hi=(w@(sub.known_natural2+sub.unk2+sub.unknown_agent2).to_numpy())/denom
            means.append(np.stack([lo,hi]))
        bounds[band]=np.mean(means,axis=0)
    lb=bounds['150+'][0]-bounds['1-49'][1]
    ub=bounds['150+'][1]-bounds['1-49'][0]
    contrasts.append(dict(species=species,clusters=len(sites),replicates=int(np.isfinite(lb).sum()),
                          diff_low95=np.nanquantile(lb,.025),diff_high95=np.nanquantile(ub,.975)))
pairs=pd.DataFrame(rows)
pairs.to_csv(out/'tree_age_forecast.csv',index=False)
print(pairs.round(4).to_string(index=False))
ct=pd.DataFrame(contrasts)
print(ct.round(4).to_string(index=False))
ct.to_csv(out/'tree_contrast_uncertainty.csv',index=False)
print(d.groupby('ageband').age.agg(['min','max']))
