"""Exploratory paired cluster bootstrap. Exact simultaneous intervals are primary."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
REPS = 10000
KEYS = ["focus_lo","focus_hi","other_lo","other_hi","certain_dead","possible_dead"]


def resample(d, rng):
    mats = [d.assign(value=1).pivot_table(index="unit",columns="age",values="value",fill_value=0)]
    mats += [d.pivot_table(index="unit",columns="age",values=k,fill_value=0) for k in KEYS]
    units = np.stack([m.reindex(columns=[0,1,2],fill_value=0).to_numpy() for m in mats],axis=1)
    profiles, counts = np.unique(units.reshape(len(units),-1).astype(int),axis=0,return_counts=True)
    weights = rng.multinomial(len(units),counts/len(units),size=REPS)
    draws = (weights @ profiles).reshape(REPS,len(mats),3)
    den = draws[:,0:1,:]
    return np.divide(draws[:,1:,:],den,out=np.full((REPS,len(KEYS),3),np.nan),where=den>0)


if __name__=="__main__":
    from evaluate import direction, classify
    data=pd.read_csv(OUT/"cohorts.csv.gz")
    rng=np.random.default_rng(20261212)
    rows=[]
    for (sp,env),g in data.groupby(["species","environment"]):
        a,b,v = (resample(g[g.arm==code],rng) for code in "ABV")
        for name,p in [("predicted",np.minimum(1,a[:,:2,:]+b[:,2:4,:])),
                       ("validation",v[:,4:6,:]),("other",b[:,2:4,:])]:
            decisions=[]
            for young,old in [(0,1),(1,2),(0,2)]:
                alpha=.0125 if old==young+1 else .025
                low=p[:,0,old]-p[:,1,young]
                high=p[:,1,old]-p[:,0,young]
                lo,hi=np.nanquantile(low,alpha),np.nanquantile(high,1-alpha)
                decisions.append(direction(lo,hi,.02))
                rows.append(dict(species=sp,environment=env,quantity=name,start=young,end=old,
                                 lo=lo,hi=hi,decision=decisions[-1],valid=int(np.isfinite(low+high).sum())))
            if sp=="Mus musculus":
                print(sp,env,name,decisions,classify(*decisions[:2]))
    pd.DataFrame(rows).to_csv(OUT/"paired_sensitivity.csv",index=False)
