"""Two independent necessary-condition screens. Python 3, numpy, scipy, pandas."""
from pathlib import Path
import numpy as np,pandas as pd,sys,json
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linprog
D=Path(__file__).resolve().parent
raw=Path(sys.argv[1])
sel=pd.read_csv(D/'selection.csv').set_index(['db','id'])
tols=[.01,.02,.05]
def bounds(q,e):
 with np.errstate(divide='ignore'):
  return -np.log1p(-np.maximum(q-e,0)),-np.log1p(-np.minimum(q+e,1))
def convex(l,u):
 # existence of increasing convex y with l<=y<=u
 v=np.minimum.accumulate(u[::-1])[::-1]
 if np.any(l>v+1e-10):return False
 for i in range(len(v)-2):
  for j in range(i+2,len(v)):
   if np.any(l[i+1:j]>v[i]+(v[j]-v[i])*np.arange(1,j-i)/(j-i)+1e-10):return False
 return True
def phase(q,e):
 a,b=bounds(q,e)
 with np.errstate(divide='ignore'):l=np.log(a).clip(-700,700);u=np.log(b).clip(-700,700)
 return any(convex(x,y) for x,y in [(l,u),(l[::-1],u[::-1]),(-u,-l),(-u[::-1],-l[::-1])])
def evo(q,x,e,free=True,second=True):
 # H = d + b X, d>=0, 0<b<1. Weak necessary bound b<=1/(1+max X).
 L,U=bounds(q,e);x=np.r_[x,0.];L=np.r_[L,0.];U=np.r_[U,np.inf if free else 0.]
 lo=0.;hi=1/(1+x.max()) if second else 1.
 # L_i - b*x_i <= U_j - b*x_j
 delta=x[:,None]-x;rhs=L[:,None]-U
 if np.any((abs(delta)<1e-12)&(rhs>1e-10)):return False
 a=delta>1e-12;b=delta< -1e-12
 if a.any():lo=max(lo,np.max(rhs[a]/delta[a]))
 if b.any():hi=min(hi,np.min(rhs[b]/delta[b]))
 # If the bands merely touch at slope zero, no positive slope is feasible.
 if np.any(b & (rhs>=-1.e-13)):return False
 return hi>0 and lo<1-1.e-13 and lo<=hi+1e-12*max(1.e-12,abs(hi),abs(lo))
def evaluate(k,r):
 row=sel.loc[k,r['id']]
 z=dict(db=k,id=r['id'],species=row.species,study=row.study)
 U,F,C,A=(np.array(r[x],float) for x in 'UFCA')
 U=U/np.maximum(1,U.sum(0));active=np.array(r['active'])&(F.sum(0)>0)
 def project(p):
  v=[]
  for _ in range(6):
   y=U@p;s=y.sum()
   if s<=1e-14:return None
   v.append(np.clip(1-s,0,1));p=y/s
  return np.array(v)
 q=project(active/active.sum())
 assert np.allclose(q,row[['q'+str(i) for i in range(6)]].to_numpy(float)/100,atol=1e-9)
 single=[project(v) for v in np.eye(len(U))[active]]
 single=[v for v in single if v is not None];z['single_n']=len(single)
 for e in tols:
  j=str(round(e*100));z['phase'+j]=int(phase(q,e));z['single'+j]=int(any(phase(v,e) for v in single)) if single else np.nan
 z.update({'q'+str(j):v for j,v in enumerate(q)})
 def drop(why):z['evo_status']=why;return z
 if not np.all(np.isfinite([U,F,C,A])) or np.min([U,F,C,A])<0:return drop('invalid')
 if np.any(C>1.e-12):return drop('clonal')
 if np.max(abs(A-U-F))>.002:return drop('A differs')
 if connected_components(U+F,directed=True,connection='strong')[0]!=1:return drop('reducible')
 ev,vec=np.linalg.eig((U+F).T);j=ev.real.argmax();v=vec[:,j].real;v/=v.sum()
 if np.min(v)<=1e-12 or not np.allclose(v@(U+F),ev[j].real*v):return drop('unstable')
 s=U.sum(0);mask=active&(s>1.e-12)
 if mask.sum()<2:return drop('fewer than two stages')
 x=(v@F)[mask]/(v@U)[mask];q=np.clip(1-s[mask],0,1)
 if not np.isfinite(x).all():return drop('undefined')
 z['n_stage']=len(q);z['evo_status']='ok'
 for i,xi,qi in zip(np.flatnonzero(mask),x,q):
  stages.append(dict(db=k,id=r['id'],stage=int(i+1),X=xi,q=qi))
 for e in tols:
  j=str(round(e*100))
  z['evo'+j]=int(evo(q,x,e))
  z['first'+j]=int(evo(q,x,e,second=False))
  z['zero'+j]=int(evo(q,x,e,free=False))
  # No common p needed for this necessary condition if there is no background.
  z['variable'+j]=int(np.all(bounds(q,e)[0]<=x/(1+x)+1.e-10))
 return z
stages=[];rows=[]
for k in ['animal','plant']:
 for r in json.loads((raw/('twoways_'+k+'.json')).read_text()):rows.append(evaluate(k,r))
a=pd.DataFrame(rows);assert len(a)==len(sel) and not a.duplicated(['db','id']).any()
a.to_csv(D/'results.csv',index=False)
pd.DataFrame(stages).to_csv(D/'stages.csv',index=False)
print(pd.crosstab(a.db,a.evo_status))
out=[]
for k,g in a.groupby('db'):
 for name in ['phase','single','evo','first','zero','variable']:
  for j in [1,2,5]:
   col=name+str(j);t=g.dropna(subset=[col]);v=t.groupby('species')[col]
   out.append(dict(db=k,test=name,pp=j,matrices=len(t),incompatible=int((t[col]==0).sum()),names=t.species.nunique(),names_any_fail=int((v.min()==0).sum()),names_all_fail=int((v.max()==0).sum()),studies=t.study.nunique()))
b=pd.DataFrame(out);b.to_csv(D/'summary.csv',index=False);print(b[b.pp==2].to_string(index=False))

