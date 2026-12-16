"""Exploratory extension after inspecting matched contrasts. No death rates enter fitting."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from network import Panel,hit,transition_score,names
from prepare import OUT

def main(folder):
    base=pd.read_csv(folder/'base23.csv')
    pairs=pd.read_csv(folder/'pairs23.csv')
    test=pd.read_csv(folder/'frozen23.csv').set_index('row')
    rates=pd.read_csv(OUT/'rates.csv').set_index('species')
    rows=[];predictions=[]
    for sp,t in test.groupby('species'):
        q=base[base.train&base.species.eq(sp)].age.quantile([.25,.5,.75])
        g=pairs[pairs.species.eq(sp)].copy()
        g['quartile']=1+np.searchsorted(q,g.age)
        if min(sum(g.train&g.quartile.eq(j)) for j in [1,4])<100:continue
        common=rates.loc[sp,names].to_numpy(float)
        for j in [1,4]:
            train=g[g.train&g.quartile.eq(j)]
            valid=g[~g.train&g.quartile.eq(j)]
            panel=Panel(train)
            theta,loss,ok=min([panel.fit(),panel.fit(initial=common)],key=lambda x:x[1])
            v=t[t.quartile==j].copy()
            v['specific']=hit(theta,v,3)
            predictions.append(v)
            rows.append(dict(species=sp,quartile=j,n=len(train),converged=ok,
                             gain_vs_common=np.mean(transition_score(common,valid)-transition_score(theta,valid)),
                             **dict(zip(names,theta))))
    pd.DataFrame(rows).to_csv(OUT/'age_rates.csv',index=False)
    t=pd.concat(predictions).join(pd.read_csv(folder/'outcomes23.csv')).dropna(subset=['y'])
    rows=[]
    for sp,g in t.groupby('species'):
        g=g[g.groupby(['z','dt']).quartile.transform('nunique')==2].copy()
        if not len(g):continue
        old=g.quartile.eq(4)
        counts=old.groupby([g.z,g.dt])
        n1=counts.transform('sum')
        n0=counts.transform('size')-n1
        w=np.where(old,n0,n1)/(n0+n1)
        for j in [1,4]:
            mask=g.quartile.eq(j)
            rows.append(dict(species=sp,quartile=j,n=int(mask.sum()),
                **{c:np.average(g.loc[mask,c],weights=w[mask]) for c in ['hit3_net','specific','y','alt']}))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'age_comparison.csv',index=False)
    print(d[d.species.isin(['Pinus contorta','Pinus ponderosa','Pseudotsuga menziesii'])].round(5).to_string(index=False))
if __name__=='__main__':main(Path(sys.argv[1]))

