"""Exploratory test of state sufficiency at fixed observation length."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from pathlib import Path
import sys
from prepare import OUT
rng=np.random.default_rng(20261211)

def resample(a,keys,target):
    # Recompute overlap after drawing entire clusters. Pool both ages in each draw.
    group,ids=pd.factorize(a.cluster)
    cell,labels=pd.factorize(pd.MultiIndex.from_frame(a[keys]))
    n=len(ids)
    if n<30:return np.nan,np.nan
    old=a.old.to_numpy(float)
    y=a[target].to_numpy()
    matrices=[csr_matrix((v,(group,cell)),shape=(n,len(labels))) for v in
              [1-old,old,(1-old)*y,old*y]]
    draws=[]
    for _ in range(40):
        counts=rng.multinomial(n,np.full(n,1/n),size=50)
        n0,n1,s0,s1=[(m.T@counts.T).T for m in matrices]
        den=(n0+n1).clip(1)
        w=(n0*n1/den).sum(axis=1)
        draws.extend(((s1*n0-s0*n1)/den).sum(axis=1)/np.where(w>0,w,np.nan))
    return np.nanquantile(draws,[.025,.975])

def compare(g,keys,target):
    a=g[g.quartile.isin([1,4])].dropna(subset=[target]).copy()
    a['old']=a.quartile.eq(4)
    a=a[a.groupby(keys).old.transform('nunique')==2].copy()
    if a.empty:return {}
    strata=a.groupby(keys)
    n1=strata.old.transform('sum')
    n0=strata.old.transform('size')-n1
    w=n0*n1/(n0+n1)
    signed=np.where(a.old,w/n1,-w/n0)
    signed=signed/signed[a.old].sum()
    assert abs(signed@a.hit3_net)<1e-10
    n=a.cluster.nunique()
    delta=signed@a[target]
    lo,hi=resample(a,keys,target)
    return dict(n=len(a),strata=strata.ngroups,clusters=n,young=-np.minimum(signed,0)@a[target],
                old=np.maximum(signed,0)@a[target],gap=delta,lo=lo,hi=hi)

def main(folder):
    t=pd.read_csv(folder/'frozen23.csv').set_index('row').join(pd.read_csv(folder/'outcomes23.csv'))
    rows=[]
    for sp,g in t.groupby('species'):
        for loc,keys in [('state_time',['z','dt']),('same_cluster',['z','dt','cluster'])]:
            for target in ['y','alt']:
                rows.append(dict(species=sp,match=loc,outcome=target,**compare(g,keys,target)))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'matched.csv',index=False)
    print(d[(d.match=='state_time')&(d.outcome=='y')][['species','n','clusters','gap','lo','hi']].round(5).to_string(index=False))
if __name__=='__main__':main(Path(sys.argv[1]))

