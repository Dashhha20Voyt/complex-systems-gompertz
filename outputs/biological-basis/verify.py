"""Independent check by explicit stratified means, without the regression identity."""
import pandas as pd,numpy as np,sys
from pathlib import Path
from scipy.stats import t
d=Path(__file__).resolve().parent
r=pd.read_csv(d/'contrasts.csv')
raw=Path(sys.argv[1])
b=pd.read_csv(raw/'base.csv',low_memory=False)
b=b[b['first']&b.region.eq('original')].copy()
p=pd.read_csv(raw/'pairs.csv')
p['y']=p.end.map(dict(enumerate([0,1,1,2,1,2,2,3])))/3
for row in r.itertuples():
 a=(b if row.outcome=='death' else p)
 a=a[a.species.eq(row.species)].dropna(subset=['y']).copy()
 a['dt']=a.dt.round(10);a['ageclass']=(a.age>row.cut+1.e-9).astype(int)
 keys=['z','dt']+(['cluster'] if row.mode=='within' and row.species!='Homo sapiens' else [])
 s=a.groupby(keys+['ageclass']).y.agg(['mean','size']).unstack().dropna()
 assert s['size'].sum().sum()==row.n
 w=1/(1/s['size'][0]+1/s['size'][1])
 means=(s['mean'].mul(w,axis=0)).sum()/w.sum()*100
 assert np.allclose(means,[row.young,row.old])
 assert abs(means[1]-means[0]-row.gap)<1.e-6
 if row.clusters>=30:
  assert np.isclose((row.pt_hi-row.gap)/t.ppf(.975,row.clusters-1),(row.family_hi-row.gap)/t.ppf(.9995,row.clusters-1))
assert len(r)==100
q=pd.read_csv(d/'transfer.csv')
g=q.iloc[1:]
assert q.iloc[0].n==g.n.sum()
print('100 estimates verified, including both group means and common support counts.')
