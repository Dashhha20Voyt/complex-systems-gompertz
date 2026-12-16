from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.optimize import minimize
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
def load():
 d=pd.read_csv(P/'analysis12.csv',low_memory=False,dtype={'id':str})
 return d[d['first']].reset_index(drop=True)
def ranks(d):
 d=d.copy()
 k=[d.domain,d.sex.where(d.domain=='human','all')]
 g=d.groupby(k).x;d['z']=(g.rank()-.5)/g.transform('size')-.5
 d['a']=np.log(d.age);d['one']=1.
 return d
def fit(t,g,cols,rel=False,equal=True):
 x=t[cols].to_numpy(float);y=t.y.to_numpy(float);off=np.log(t.dt.to_numpy()/(t.age.to_numpy() if rel else 1))
 w=1/t.groupby('domain').y.transform('size').to_numpy() if equal else np.ones(len(t));w=w/w.sum()
 def fn(b):
  h=np.exp(np.clip(off+x@b,-400,50));q=-np.expm1(-h)
  loss=np.where(y>0,-np.log(q),h)
  grad=np.where(y>0,-h*np.exp(-h)/q,h)
  return w@loss,x.T@(w*grad)
 start=np.zeros(len(cols));start[0]=-2.
 r=minimize(fn,start,jac=True,method='BFGS',options={'gtol':1e-8})
 assert np.linalg.norm(r.jac)<1e-5,(r.message,r.jac)
 H=g.dt.to_numpy()*np.exp(g[cols].to_numpy(float)@r.x)/(g.age.to_numpy() if rel else 1)
 return H,dict(zip(cols,r.x))
def local(g,cols,by='group'):
 h=np.empty(len(g));co=[]
 for k in g[by].unique():
  j=g[by].eq(k).to_numpy();h[j],b=fit(g[~j],g[j],cols);co.append(dict(held=k,**b))
 return h,co
def boot(g,arrays):
 # Conditional uncertainty, keeping the trained predictions fixed. Sample whole clusters.
 x=pd.DataFrame(arrays).groupby(g.cluster.to_numpy()).sum().to_numpy()
 rng=np.random.default_rng(3125);out=[]
 for i in range(60):
  a=x[rng.integers(len(x),size=(50,len(x)))].sum(1)
  out.append(np.column_stack([a[:,0]/np.maximum(a[:,1],1),a[:,2]/a[:,3],a[:,4]/a[:,3]]))
 return np.quantile(np.vstack(out),[.025,.975],axis=0).T.flatten()
def loss(g,h):return np.where(g.y.to_numpy()>0,-np.log(-np.expm1(-h)),h)
def prob(h):return -np.expm1(-h)
def bands(g):
 a,b=g.age.quantile([1/3,2/3]);return np.where(g.age<=a,1,np.where(g.age<=b,2,3))
scores=[];cuts=[];coeff=[];diagnostics=[]
def assess(d,tag):
 for name,g in d.groupby('domain'):
  t=d[d.domain!=name];j=bands(g);y=g.y.to_numpy()
  h={}
  for m,cols in [('transfer',['one','a','z']),('age',['one','a']),('fixed',['one','z']),('relative',['one','z'])]:
   h[m],b=fit(t,g,cols,m=='relative');coeff.append(dict(tag=tag,domain=name,model=m,**b))
  for m,cols in [('local',['one','a','z']),('local_age',['one','a'])]:
   h[m],co=local(g,cols);coeff.extend(dict(tag=tag,domain=name,model=m,**b) for b in co)
  for m,v in h.items():
   p=prob(v);l=loss(g,v)
   scores.append(dict(tag=tag,domain=name,model=m,n=len(g),units=g.id.nunique(),clusters=g.cluster.nunique(),events=y.sum(),obs=y.mean(),pred=p.mean(),ratio=p.sum()/y.sum(),logloss=l.mean(),brier=np.mean((p-y)**2)))
   for k in [1,2,3]:
    a=j==k
    cuts.append(dict(tag=tag,domain=name,model=m,band=k,age0=g.age[a].min(),age1=g.age[a].max(),n=a.sum(),events=y[a].sum(),obs=y[a].mean(),pred=p[a].mean(),ratio=p[a].sum()/y[a].sum(),duration=g.dt[a].mean(),z=g.z[a].mean()))
  if tag=='main':
   p=prob(h['transfer']);l=loss(g,h['transfer'])
   bounds=boot(g,dict(p=p,y=y,local=l-loss(g,h['local']),n=np.ones(len(g)),age=l-loss(g,h['age'])))
   diagnostics.append(dict(domain=name,**dict(zip('ratio_lo ratio_hi local_lo local_hi age_lo age_hi'.split(),bounds))))
def trees(d):
 s=[];b=[];co=[];paired=[]
 for sp,g in d[d.domain=='tree'].groupby('sp'):
  if len(g)<2000:continue
  g=g.copy();g['c']=g.x/10;g['diam']=np.log(g.dia);g['a2']=(g.a-4)**2
  print('species',sp,g.groupby('group').y.agg(['size','sum']).to_dict())
  assert g.dia.gt(0).all()
  j=bands(g);y=g.y.to_numpy()
  for m,cols in [('age',['one','a']),('crown',['one','c']),('both',['one','a','c']),('size_age',['one','a','a2','diam']),('full',['one','a','a2','diam','c'])]:
   h,cc=local(g,cols);co.extend(dict(sp=sp,model=m,**v) for v in cc)
   for k in ['all',*g.group.unique()]:
    f=np.ones(len(g),bool) if k=='all' else g.group.eq(k).to_numpy()
    s.append(dict(sp=sp,model=m,held=k,n=f.sum(),obs=y[f].mean(),pred=prob(h[f]).mean(),ratio=prob(h[f]).sum()/y[f].sum() if y[f].sum() else np.nan,logloss=loss(g,h)[f].mean()))
   for k in [1,2,3]:
    f=j==k
    b.append(dict(sp=sp,model=m,band=k,n=f.sum(),events=y[f].sum(),age0=g.age[f].min(),age1=g.age[f].max(),age=g.age[f].median(),dt=g.dt[f].mean(),cr=-g.x[f].mean(),obs=y[f].mean(),pred=prob(h[f]).mean()))
  for k in [1,2,3]:
   q=g[j==k];v=q[q.y==0];u=v[v.nextCR.between(1,100)]
   paired.append(dict(sp=sp,band=k,n=len(q),surv=len(v),paired=len(u),selection=q.x.mean()-v.x.mean(),missing=v.x.mean()-u.x.mean(),within=(u.nextCR+u.x).mean(),net=u.nextCR.mean()+q.x.mean()))
 for n,a in [('species',s),('tree_bands',b),('tree_coeff',co),('paired',paired)]:pd.DataFrame(a).to_csv(O/(n+'.csv'),index=False)
if __name__=='__main__':
 d=load();a=ranks(d);assess(a,'main')
 b=d.sort_values('age').drop_duplicates(['domain','id']);assess(ranks(b),'first_visit')
 trees(a)
 for n,g in [('scores',scores),('bands',cuts),('coeff',coeff),('uncertainty',diagnostics)]:pd.DataFrame(g).to_csv(O/(n+'.csv'),index=False)
 print(pd.DataFrame(scores).query("tag=='main'").round(4).to_string(index=False))


