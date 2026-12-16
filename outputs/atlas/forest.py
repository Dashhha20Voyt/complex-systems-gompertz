from pathlib import Path
import sys, numpy as np,pandas as pd
O=Path(__file__).resolve().parent
sys.path.insert(0,str(O.parent/'reliability-bounds'))
import prepare as f
P=f.P
# share exact tree eligibility and deduplication code, replace trait selection
import inspect
src=inspect.getsource(f.extract)
src=src[:src.index(' n=len(s)')]+" s['sp']=s.SPCD\n"+src[src.index(" s['state']"):]
src=src.replace('sp species stem root TOTAGE','sp TOTAGE')
exec(src,vars(f))
d=pd.concat([f.extract(k) for k in f.train+f.test],ignore_index=True)
m=pd.read_csv(P/'species13.csv',encoding='latin1')
d=d.merge(m[['SPCD','GENUS','SPECIES']],left_on='sp',right_on='SPCD',how='left',validate='m:1')
rng=np.random.default_rng(1284)
out=[]
for (g,s),b in d.groupby(['GENUS','SPECIES'],dropna=False):
 r=dict(species=str(g)+' '+str(s),n=len(b),dead=int(b.y.sum()),plots=b['plot'].nunique(),states=' '.join(sorted(b.state.unique())),age_min=b.TOTAGE.min(),age_max=b.TOTAGE.max())
 out.append(r)
 if len(b)<100:continue
 a,z=b.TOTAGE.quantile([1/3,2/3])
 if a>=z:continue
 l=b.TOTAGE<=a;h=b.TOTAGE>=z
 c=pd.DataFrame(dict(l=l.astype(int),h=h.astype(int),yl=l*b.y,yh=h*b.y)).groupby(b['plot']).sum().values
 if min(c.sum(0)[:2])<25 or len(c)<10:continue
 n1,n2,y1,y2=c.sum(0)
 r.update(young_max=a,old_min=z,n1=n1,n2=n2,dead1=y1,dead2=y2,young_pct=100*y1/n1,old_pct=100*y2/n2,delta=100*(y2/n2-y1/n1),dt1=b.dt[l].mean(),dt2=b.dt[h].mean())
 a1,a2,b1,b2=np.array([c[rng.integers(len(c),size=len(c))].sum(0) for i in range(1500)]).T
 v=(a1>0)&(a2>0)
 r['lo'],r['hi']=np.quantile(100*(b2[v]/a2[v]-b1[v]/a1[v]),[.025,.975])
 r['trend']='sparse' if y1+y2<10 or min(y1,y2)==0 else 'up' if r['lo']>0 else 'down' if r['hi']<0 else 'unclear'
t=pd.DataFrame(out).sort_values('n',ascending=False);t.to_csv(O/'forest.csv',index=False)
print(len(d),t.trend.value_counts(dropna=False),t.species.tolist(),t.head(8)[['species','n','delta','lo','hi']])
