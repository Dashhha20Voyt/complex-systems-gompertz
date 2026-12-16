from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.optimize import minimize
from scipy.linalg import expm
from functools import lru_cache
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
def data(th):
 d=pd.read_csv(P/'analysis12.csv',low_memory=False,dtype={'id':str})
 t=d[(d.domain=='tree')&d['first']].copy()
 m=d[d.domain=='mouse'].sort_values(['id','age']).copy()
 c,f=[(60,.25),(70,.20)][th]
 t['s']=(-t.x<c).astype(int);t['s2']=(t.nextCR<c).astype(float).where((t.y==0)&t.nextCR.between(1,100))
 t['gap']=t.dt;t['band']=np.searchsorted([62,115],t.age)
 m['s']=(m.x>=f).astype(int);m['gap']=m.groupby('id').age.shift(-1)-m.age
 m['s2']=m.groupby('id').s.shift(-1).where((m.gap*365.25).between(14,200))
 m['band']=np.searchsorted([1.59,2.014],m.age)
 return pd.concat([t,m],ignore_index=True)[['domain','group','cluster','id','age','band','s','s2','dt','gap','y']]
def pack(d,trans):
 time,out=('gap','s2') if trans else ('dt','y')
 v=d[['band','s',time,out]].dropna().copy()
 v[time]=v[time].round(9)
 r=v.groupby(['band','s',time])[out].agg(['size','sum']).reset_index()
 return (r.band.to_numpy(),r.s.to_numpy(),r[time].to_numpy(),r['size'].to_numpy(),r['sum'].to_numpy())
def rates(z,mode):
 a=np.exp(z[:3]);b=np.exp(z[3:6]);scale=a+b if mode=='clock' else np.ones(3)
 k=scale*np.exp(z[6]);h=k+scale*np.exp(z[7])
 return a,b,k,h
def prob(z,mode,g,x,t):
 a,b,k,h=[v[g] for v in rates(z,mode)]
 m=(a+b+k+h)/2;v=(b+h-a-k)/2;w=np.sqrt(v*v+a*b)
 # exp(A t) after taking out exp((-m+w)t). The other eigenmode has relative weight exp(-2wt).
 u=-np.expm1(-2*w*t)/(2*w)
 e0=np.where(x==0,1+(v-w)*u,b*u)
 e1=np.where(x==0,a*u,1+(-v-w)*u)
 total=e0+e1
 logS=(w-m)*t+np.log(total)
 return logS,e1/total
def fit(d,mode,fixed=None):
 c=pack(d,True)
 if fixed is None:y=pack(d,False)
 def fn(z):
  p=z if fixed is None else np.r_[z,fixed]
  q=prob(p,mode,*c[:3])[1]
  L=-np.sum(c[4]*np.log(q)+(c[3]-c[4])*np.log1p(-q))
  n=c[3].sum()
  if fixed is None:
   s=prob(p,mode,*y[:3])[0]
   L-=np.sum(y[4]*np.log(-np.expm1(s))+(y[3]-y[4])*s)
   n+=y[3].sum()
  return L/n
 def fg(z):
  eye=np.eye(len(z))
  return fn(z),np.array([np.imag(fn(z+1e-18j*row))/1e-18 for row in eye])
 tau=d.dt.median()
 starts=[]
 for u in [.25,1.5]:
  z=np.log([.3*u/tau]*3+[u/tau]*3)
  if fixed is None:z=np.r_[z,np.log(np.array([.06,.15])/(1 if mode=='clock' else tau))]
  res=minimize(fg,z,method='L-BFGS-B',jac=True,bounds=[(-13,6)]*len(z),options={'maxiter':600,'maxls':80,'ftol':1e-13,'gtol':1e-9})
  assert res.success and np.isfinite(res.fun),(res.message,res.x,res.fun,res.jac,mode,fixed)
  starts.append(res)
 r=min(starts,key=lambda x:x.fun)
 return (r.x if fixed is None else np.r_[r.x,fixed]),r.fun,max(q.fun-r.fun for q in starts)
def predict(z,mode,d):
 s,q=prob(z,mode,d.band.to_numpy(),d.s.to_numpy(),d.dt.to_numpy())
 return -np.expm1(s),np.where(d.y==1,-np.log(-np.expm1(s)),-s)
def check():
 for mode in ['clock','year']:
  z=np.log([.21,.39,.61,.8,.2,.1,.24,.53])
  for j in range(3):
   a,b,k,h=[x[j] for x in rates(z,mode)]
   for t in [.04,.25,1,10]:
    E=expm(np.array([[-a-k,a],[b,-b-h]])*t)
    for x in [0,1]:
     s,q=prob(z,mode,j,x,t)
     assert np.allclose([np.exp(s),q],[E[x].sum(),E[x,1]/E[x].sum()],atol=1e-12,rtol=1e-11)
def boot(g):
 x=g.groupby('cluster')[['pred','y','diff','gain','unit']].sum().to_numpy()
 rng=np.random.default_rng(26);r=[]
 for i in range(60):
  a=x[rng.integers(len(x),size=(50,len(x)))].sum(1)
  r.append(np.c_[a[:,0]/a[:,1],a[:,2]/a[:,4],a[:,3]/a[:,4]])
 return np.quantile(np.vstack(r),[.025,.975],axis=0).T.ravel()
def main():
 check();fits=[];scores=[];bands=[];counts=[];folds=[]
 def record(tag,domain,held,model,mode,out):
  z,obj,gap=out
  for j,(a,b,k,h) in enumerate(zip(*rates(z,mode))):
   fits.append(dict(tag=tag,domain=domain,held=held,model=model,band=j+1,damage=a,repair=b,k0=k,k1=h,m0=np.exp(z[6]),m1=np.exp(z[6])+np.exp(z[7]),objective=obj,start_gap=gap,bound=bool(np.any((z< -12.999)|(z>5.999)))))
 for th,tag in enumerate(['main','threshold']):
  d=data(th)
  for dom in ['tree','mouse']:
   g=d[d.domain==dom].copy();t=d[d.domain!=dom].copy()
   for (j,x),u in g.groupby(['band','s']):
    counts.append(dict(tag=tag,domain=dom,band=j+1,state=x,visits=len(u),deaths=u.y.sum(),pairs=u.s2.count(),to1=u.s2.sum(),gap=u.loc[u.s2.notna(),'gap'].mean()))
   for mode in ['clock','year']:
    f=fit(t,mode);record(tag,t.domain.iloc[0],'source','source_'+mode,mode,f)
    for k in sorted(g.group.unique()):
     v=g[g.group!=k];test=g[g.group==k]
     # Transfer fits have access only to conditional paired transitions, without target death labels or counts of missing visits.
     a=v.loc[v.s2.notna(),['band','s','gap','s2','dt']]
     for m in ([mode,'local'] if mode=='clock' else [mode]):
      res=fit(v,mode) if m=='local' else fit(a,mode,f[0][6:])
      record(tag,dom,k,m,mode,res)
      p,l=predict(res[0],mode,test)
      g.loc[test.index,m]=p;g.loc[test.index,m+'_loss']=l
      folds.append(dict(tag=tag,domain=dom,held=k,model=m,n=len(test),events=test.y.sum(),obs=test.y.mean(),pred=p.mean(),loss=l.mean()))
   assert not g[['clock','local','year']].isna().any().any()
   g['pred']=g.clock;g['diff']=g.clock_loss-g.local_loss;g['gain']=g.year_loss-g.clock_loss;g['unit']=1
   ci=boot(g)
   for m in ['clock','year','local']:
    scores.append(dict(tag=tag,domain=dom,model=m,n=len(g),units=g.id.nunique(),pairs=g.s2.count(),obs=g.y.mean(),pred=g[m].mean(),ratio=g[m].sum()/g.y.sum(),loss=g[m+'_loss'].mean(),brier=((g[m]-g.y)**2).mean(),**(dict(zip('rlo rhi dlo dhi glo ghi'.split(),ci)) if m=='clock' else {})))
    for j,u in g.groupby('band'):
     bands.append(dict(tag=tag,domain=dom,model=m,band=j+1,n=len(u),age0=u.age.min(),age1=u.age.max(),obs=u.y.mean(),pred=u[m].mean(),ratio=u[m].sum()/u.y.sum(),state1=u.s.mean()))
 for n,a in [('scores',scores),('bands',bands),('counts',counts),('fits',fits),('folds',folds)]:pd.DataFrame(a).to_csv(O/(n+'.csv'),index=False)
 print(pd.DataFrame(scores).round(5).to_string(index=False))
if __name__=='__main__':main()


