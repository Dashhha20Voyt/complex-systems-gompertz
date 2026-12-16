from prepare import *
from itertools import combinations
# Exploratory comparison after main validation, no fitting. Shared plot/interval and 20-year age bin.
d=pd.read_csv(P/'fia13.csv');d=d[d.state.isin(test)].copy()
# Recover actual measurement window by re-reading linkage from the original files via prepare.py.
assert 'window' in d.columns
d['bin']=d.TOTAGE//20;d['bio']=d.cause.isin([10,20,50]).astype(float);d['weather']=d.cause.eq(50).astype(float)
a=d.groupby(['plot','window','bin','species','stem'])[['bio','weather','y']].mean().reset_index()
b=a.merge(a,on=['plot','window','bin'],suffixes=('_lo','_hi'))
b=b[b.stem_lo<b.stem_hi].copy()
rows=[]
for (lo,hi),g in b.groupby(['species_lo','species_hi']):
 r=dict(lower=lo,higher=hi,groups=len(g),plots=g['plot'].nunique(),pressure_gap=g.stem_hi.mean()-g.stem_lo.mean())
 for v in ['bio','weather','y']:
  r[v+'_lo']=g[v+'_lo'].mean();r[v+'_hi']=g[v+'_hi'].mean()
  a=g.assign(diff=g[v+'_hi']-g[v+'_lo']).groupby('plot')['diff'].agg(['sum','size']).to_numpy()
  rng=np.random.default_rng(2026);s=a[rng.integers(len(a),size=(3000,len(a)))].sum(1)
  r[v+'_l'],r[v+'_u']=np.quantile(s[:,0]/s[:,1],[.025,.975])
 rows.append(r)
r=pd.DataFrame(rows).sort_values('plots',ascending=False);r.to_csv(O/'pairs.csv',index=False)
print(r[r.plots>=30][['lower','higher','groups','plots','bio_lo','bio_hi','bio_l','bio_u','weather_lo','weather_hi']].round(5).to_string(index=False))

