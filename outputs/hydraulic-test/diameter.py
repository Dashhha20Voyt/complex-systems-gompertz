"""Post hoc check restricted to identical recorded crown ratios."""
import pandas as pd,numpy as np,sys
from pathlib import Path
p=Path(sys.argv[1])
t=pd.read_csv(p/'reserve16.csv')
t=t[t.state.isin('AZ UT NV NM CO ID WY MT'.split())]
v=t.merge(t,on=['cluster','SPCD','MEASYEAR','dt','CR','state'],suffixes=('_o','_y'))
v=v[v.age_o>=v.age_y+20].copy()
v['ratio']=np.exp(abs(np.log(v.DIA_o/v.DIA_y)))
v['diff']=v.y_o-v.y_y
rng=np.random.default_rng(952)
rows=[]
for k in [np.inf,1.5,1.25,1.1]:
    u=v[v.ratio<=k+1e-8]
    b=u.groupby('cluster')['diff'].agg(['sum','size']).to_numpy()
    r=[]
    for _ in range(100):
        a=b[rng.integers(len(b),size=(200,len(b)))].sum(1)
        r.extend(a[:,0]/a[:,1])
    rows.append([k,len(u),len(b),u.SPCD.nunique(),u.y_o.mean(),u.y_y.mean(),u['diff'].mean(),*np.quantile(r,[.025,.975])])
d=pd.DataFrame(rows,columns='ratio pairs plots species old young diff lo hi'.split())
d.to_csv(Path(__file__).with_name('diameter.csv'),index=False)
print(d.to_string(index=False))

