"""Python 3, numpy, pandas, scipy. Run with the directory containing base.csv and pairs.csv."""
from pathlib import Path
import pandas as pd,numpy as np,sys,json,hashlib
from scipy.stats import t
out=Path(__file__).resolve().parent
raw=Path(sys.argv[1])
M='Mus musculus';P='Plantago lanceolata';H='Homo sapiens'
base=pd.read_csv(raw/'base.csv',low_memory=False)
base=base[(base.region=='original')&base['first']].copy()
pairs=pd.read_csv(raw/'pairs.csv')
assert base.age.notna().all() and pairs.age.notna().all()
cuts=base.groupby('species').age.median().to_dict();cuts[P]=.5
pairs['y']=pairs.end.astype(int).map(lambda j:int(j).bit_count()/3)
def calc(a,keys):
 a=a.copy()
 a['s']=a.groupby(keys,sort=False).ngroup()
 a=a[a.groupby('s').old.transform('nunique')==2].copy()
 if not len(a):return dict(n=0)
 y=a.y.to_numpy();g=a.old.to_numpy(dtype=float)
 p=a.groupby('s').old.transform('mean').to_numpy()
 x=g-p;w=x@x
 lo=x@y.clip(0,1)/w
 beta=(x*y).sum()/w
 old=(x*g*y).sum()/w;young=-(x*(1-g)*y).sum()/w
 assert abs(beta-old+young)<1.e-10
 a['score']=x*(y-a.groupby('s').y.transform('mean').to_numpy()-beta*x)
 v=a.groupby('cluster').score.sum().to_numpy()/w
 m=len(v);se=np.sqrt(np.sum(v*v)*m/(m-1)) if m>1 else np.nan
 assert abs(v.sum())<1.e-8
 d=dict(n=len(a),n_old=int(g.sum()),clusters=m,strata=a.s.nunique(),young=100*young,old=100*old,gap=100*beta,floor=50*abs(beta))
 if m>=30:
  for name,alpha in [('pt',.05),('family',.05/50)]:
   r=100*t.ppf(1-alpha/2,m-1)*se;d[name+'_lo']=d['gap']-r;d[name+'_hi']=d['gap']+r
 return d
rows=[]
for outcome,table in [('death',base),('signs',pairs)]:
 for sp,a in table.groupby('species'):
  a=a.copy();a['old']=a.age>cuts[sp];a['dt']=a.dt.round(10)
  assert a[['dt','cluster','z']].notna().all().all()
  for mode in ['within','pooled']:
   keys=['z','dt']+(['cluster'] if mode=='within' and sp!=H else [])
   z=calc(a.dropna(subset=['y']),keys)
   z.update(species=sp,outcome=outcome,mode=mode,cut=cuts[sp],total=len(a),known=int(a.y.count()))
   if outcome=='death':
    for name,impute in [('min',~a.old),('max',a.old)]:
     v=calc(a.assign(y=a.y.fillna(impute.astype(float))),keys)
     z['all_n']=v['n'];z[name+'_missing']=v.get('gap')
   rows.append(z)
d=pd.DataFrame(rows)
assert len(d)==100
d.to_csv(out/'contrasts.csv',index=False,float_format='%.10g')
(out/'input_hashes.json').write_text(json.dumps({f:hashlib.sha256((raw/f).read_bytes()).hexdigest() for f in ['base.csv','pairs.csv']},indent=2))
for outcome,g in d[d['mode']=='within'].groupby('outcome'):
 print(outcome);print(g[['species','n','clusters','young','old','gap','pt_lo','pt_hi','min_missing','max_missing']].round(2).to_string(index=False))
 print('family',g.loc[(g.family_lo>0)|(g.family_hi<0),'species'].tolist())

