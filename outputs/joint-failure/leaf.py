"""Spatial association and held-out species prediction. Edges are zero-based."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
from scipy.stats import rankdata
D=Path(__file__).resolve().parent
nodes=pd.read_csv(D/'nodes.csv.gz');edges=pd.read_csv(D/'edges.csv.gz')
rng=np.random.default_rng(20261209)
def auc(y,p):
    n=y.sum();m=len(y)-n
    return (rankdata(p)[y==1].sum()-n*(n+1)/2)/(n*m) if n*m>0 else np.nan
def fit(x,y,z):
    mu=x.mean(0);sd=x.std(0);sd[sd==0]=1
    x=np.column_stack([np.ones(len(x)),(x-mu)/sd]);z=np.column_stack([np.ones(len(z)),(z-mu)/sd])
    def obj(b):
        t=x@b
        return np.logaddexp(0,t).sum()-y@t+.5*b[1:]@b[1:],x.T@(expit(t)-y)+np.r_[0,b[1:]]
    f=minimize(obj,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-12})
    assert f.success
    return expit(z@f.x)
records=[];panels=[]
for name,v in nodes.groupby('leaf'):
    e=edges[edges.leaf==name];a=e.i.to_numpy();b=e.j.to_numpy()
    width=v.v.to_numpy(float);y=v.delta.to_numpy(int);t=v.t.to_numpy(float)
    assert np.isfinite(width).all() and np.array_equal(np.isfinite(t),y==1)
    lo=v.lower.iloc[0];hi=v.upper.iloc[0]
    outside=(t<lo)|(t>hi);dup=v.ori_region.duplicated(keep=False).to_numpy()
    orig=v.ori_region.to_numpy();species=name.split('_')[0]
    for variant,keep in [('all',np.ones(len(v),bool)),('unique',~dup&~outside)]:
        ok=keep[a]&keep[b]&(orig[a]!=orig[b]);i=a[ok];j=b[ok]
        degree=np.bincount(np.r_[i,j],minlength=len(v))
        # Conditional label randomization within thickness quartile and exact degree.
        bins=np.searchsorted(np.quantile(width[keep],[.25,.5,.75]),width)
        key=degree*4+bins;inds=[np.flatnonzero(keep&(key==k)) for k in np.unique(key[keep])]
        count=near=0.;obs=int((y[i]*y[j]).sum())
        def close(t):return np.abs(t[i]-t[j])<=.05*(hi-lo)
        nearobs=int(close(t).sum());order=np.arange(len(v));ge=0
        for rep in range(499):
            for ix in inds:order[ix]=rng.permutation(ix)
            u=y[order];c=int((u[i]*u[j]).sum());count+=c;ge+=c>=obs
            near+=close(t[order]).sum()
        records.append(dict(species=species,leaf=name,variant=variant,n=keep.sum(),events=y[keep].sum(),edges=len(i),joint=obs,expected=count/499,near=nearobs,expected_near=near/499,p=(1+ge)/500,outside=outside.sum()))
        early=(t<=(lo+hi)/2)&keep
        local=np.bincount(np.r_[i,j],weights=np.r_[early[j],early[i]],minlength=len(v))/np.maximum(degree,1)
        use=keep&~early
        panels.append(pd.DataFrame(dict(species=species,leaf=name,variant=variant,y=y[use],width=np.log1p(width[use]),degree=np.log1p(degree[use]),early=early.sum()/keep.sum(),start=lo,stop=hi,local=local[use])))
r=pd.DataFrame(records);r.to_csv(D/'leaf_pairs.csv',index=False)
data=pd.concat(panels);scores=[]
for variant,h in data.groupby('variant'):
    for sp,v in h.groupby('species'):
        tr=h[h.species!=sp];x=['width','degree','early','start','stop']
        v=v.copy()
        for model,fields in [('baseline',x),('neighbors',x+['local'])]:
            v[model]=fit(tr[fields].to_numpy(),tr.y.to_numpy(),v[fields].to_numpy())
        for leaf,g in v.groupby('leaf'):
            y=g.y.to_numpy()
            for model in ['baseline','neighbors']:
                p=g[model].to_numpy()
                scores.append(dict(variant=variant,species=sp,leaf=leaf,model=model,n=len(g),observed=y.mean(),pred=p.mean(),auc=auc(y,p),brier=np.mean((p-y)**2)))
s=pd.DataFrame(scores);s.to_csv(D/'leaf_scores.csv',index=False)
print(r.groupby('variant')[['n','events','edges','joint','expected','near','expected_near','outside']].sum().to_string())
print(s.groupby(['variant','model'])[['auc','brier']].mean())

