"""Fit the colony model with positive polyp counts only, then score frozen forecasts."""
from pathlib import Path
import sys
import hashlib
import itertools
import math
import numpy as np
import pandas as pd
from scipy.special import comb
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent
KEY = ["expt","tank","disc","ind"]


def load(study):
    p = pd.read_csv(OUT/f"{study}.csv")
    assert not p.duplicated(KEY+["age"]).any()
    if study=="light":
        return p[p.dose.eq(124)].copy(), [1,2,3,4]
    # Experiment 2 has all baseline observations coded as zero sediment. Link the
    # assigned regimen by disc (metadata only), without selecting surviving colonies.
    disc = ["expt","tank","disc"]
    assigned = p[p.age.eq(14)][disc+["dose"]].drop_duplicates()
    assert not assigned.duplicated(disc).any()
    r = p.merge(assigned.rename(columns={"dose":"assigned"}),on=disc,how="left")
    unknown = r[r.assigned.isna()]
    print("discs lacking assigned dose",unknown[disc].drop_duplicates().shape[0])
    return r[r.assigned.eq(0) & r.dose.eq(0)].copy(), [9,14]


def matches(p, age1, age2):
    one=p[p.age.eq(age1) & p.n.gt(0) & p.alive.eq(1)]
    two=p[p.age.eq(age2) & p.n.gt(0) & p.alive.eq(1)]
    return one[KEY+["n"]].merge(two[KEY+["n"]],on=KEY,suffixes=("","_next"),
                                validate="one_to_one")


def likelihood(pairs):
    # Distribution of total positive descendants from j founding lines is a
    # shifted negative binomial. Condition out the unobserved zero outcomes.
    data=pairs.groupby(["n","n_next"]).size()
    n,m=np.array(data.index.tolist()).T
    j=np.arange(1,min(n.max(),m.max())+1)[None,:]
    n,m=n[:,None],m[:,None]
    factors=comb(n,j)*comb(m-1,j-1)
    def nll(params):
        a,b=params
        w=(factors*a**np.maximum(n-j,0)*((1-a)*(1-b))**j
           *b**np.maximum(m-j,0)).sum(axis=1)
        return -np.dot(data.to_numpy(),np.log(w)-np.log(-np.expm1(n[:,0]*np.log(a))))
    return nll


def fit(pairs):
    if len(pairs)==0 or not (pairs.n>1).any():
        raise ValueError("Insufficient positive pairs to identify a")
    objective=likelihood(pairs)
    fits=[minimize(objective, start, method="Nelder-Mead", bounds=[(1e-8,1-1e-8)]*2,
                   options={"xatol":1e-9,"fatol":1e-9,"maxiter":1500})
          for start in [(0.15,0.2),(0.5,0.5),(0.8,0.2)]]
    chosen=min(fits,key=lambda f:f.fun)
    assert chosen.success
    return chosen.x


def forecast(n,a,b,steps):
    extinct = 0.
    out = []
    for _ in range(steps):
        extinct = a+(1-a)*(1-b)*extinct/(1-b*extinct)
        out.append(extinct**np.asarray(n,float))
    return np.array(out).T


def interval(cum):
    return np.diff(np.r_[0.,cum]) / (1-np.r_[0.,cum[:-1]])


def predict():
    rows, fits=[],[]
    for study in ("sediment","light"):
        p,ages=load(study)
        for climate,g in p.groupby("climate"):
            base=g[g.age.eq(ages[0])]
            if study=="light":
                base=base[base.expt.eq(2)]
            tank=int(base.tank.max())
            sample=base[base.tank.eq(tank) & base.alive.eq(1) & base.n.gt(0)]
            donor=g[~g.tank.eq(tank)]
            if study=="light":
                donor=donor[donor.expt.eq(1)]
            pairs=matches(donor,*ages[:2])
            assert set(pairs.tank).isdisjoint(sample.tank)
            for omit in ["none",*sorted(pairs.tank.unique())]:
                training=pairs if omit=="none" else pairs[pairs.tank.ne(omit)]
                a,b=fit(training)
                out=forecast(sample.n,a,b,len(ages)-1)
                qs=interval(out.mean(axis=0))
                fits.append(dict(study=study,climate=climate,tank=tank,omit=omit,positive_pairs=len(training),
                                 donors=training.tank.nunique(),initial=len(out),a=a,b=b,q1=qs[0],
                                 q2=(qs[1] if len(qs)>1 else np.nan),q3=(qs[2] if len(qs)>2 else np.nan)))
                if omit=="none":
                    for ix,o in zip(sample.itertuples(),out):
                        rows.append(dict(study=study,climate=climate,expt=ix.expt,tank=tank,disc=ix.disc,
                                         ind=ix.ind,n=ix.n,**{f"F{i+1}":v for i,v in enumerate(o)}))
    pred=pd.DataFrame(rows)
    pred.to_csv(OUT/"frozen.csv",index=False)
    pd.DataFrame(fits).to_csv(OUT/"fits.csv",index=False)
    print("forecast SHA256", hashlib.sha256((OUT/"frozen.csv").read_bytes()).hexdigest())
    print(pd.DataFrame(fits).query("omit=='none'").to_string(index=False))


def scores():
    pred=pd.read_csv(OUT/"frozen.csv")
    rng=np.random.default_rng(108)
    rows,contrasts,quality=[],[],[]
    for study in ("sediment","light"):
        p,ages=load(study)
        for c,h in pred[pred.study.eq(study)].groupby("climate"):
            g=p[p.climate.eq(c)]
            tank=h.tank.iloc[0]
            h=h.copy()
            donor=g[g.tank.ne(tank)]
            if study=="light":
                donor=donor[donor.expt.eq(1)]
            for t,age in enumerate(ages):
                obs=g[g.age.eq(age)][KEY+["alive"]].rename(columns={"alive":f"status{t}"})
                h=h.merge(obs,on=KEY,how="left",validate="one_to_one")
            states=h[[f"status{i}" for i in range(len(ages))]].to_numpy(dtype=float)
            tracks=g.pivot(index=KEY,columns="age",values="alive").to_numpy()
            revived=sum(any(v>0 for v in np.diff(track[np.isfinite(track)])) for track in tracks)
            quality.append(dict(study=study,climate=c,all_rows=len(g),missing_count=g.n.isna().sum(),
                                mismatch=int(((g.n>0)!=g.alive.astype(bool)).sum()),
                                any_zero_then_alive_in_all_groups=revived,
                                target_any_missing=int(np.isnan(states).any(axis=1).sum())))
            # Compare raw paired statuses. Do not repair resurrection labels in the main analysis.
            groups,disc_index=np.unique(h.disc,return_inverse=True)
            cum=h.filter(regex=r"^F[123]$").iloc[:,:len(ages)-1].to_numpy().mean(axis=0)
            qs=interval(cum)
            def census(x,i):
                at=x[:,i-1]==1
                dead=at & (x[:,i]==0)
                lost=at & ~np.isfinite(x[:,i])
                return np.array([at.sum(),dead.sum(),lost.sum()])
            bydisc=np.stack([[census(states[disc_index==j],i) for i in range(1,len(ages))]
                             for j in range(len(groups))])
            total=bydisc.sum(axis=0)
            obs_p=[]
            for i,(at,dead,lost) in enumerate(total):
                q=dead/(at-lost) if at>lost else np.nan
                obs_p.append(q)
                ref=np.nan
                if i==0:
                    d0=donor[donor.age.eq(ages[0])&donor.alive.eq(1)&donor.n.gt(0)][KEY]
                    d1=donor[donor.age.eq(ages[1])][KEY+["alive"]]
                    lab=d0.merge(d1,on=KEY)
                    ref=1-lab.alive.mean()
                rows.append(dict(study=study,climate=c,tank=tank,start=ages[i],end=ages[i+1],
                                 discs=len(groups),at_risk=at,deaths=dead,missing=lost,predicted=qs[i],
                                 observed=q,lower=dead/at if at else np.nan,
                                 upper=(dead+lost)/at if at else np.nan,donor_risk_reference=ref))
            if len(ages)>2:
                # Conditional on these tanks. Bootstrap whole discs, not individual polyps.
                weights=rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=10000)
                tall=np.einsum("bd,dij->bij",weights,bydisc)
                denom=tall[:,:,0]-tall[:,:,2]
                rates=np.divide(tall[:,:,1],denom,out=np.full_like(denom,np.nan,dtype=float),where=denom>0)
                for i in range(1,len(qs)):
                    delta=rates[:,i]-rates[:,i-1]
                    contrast=np.array(obs_p)[i]-np.array(obs_p)[i-1]
                    limits=np.nanquantile(delta,[.025,.975])
                    contrasts.append(dict(study=study,climate=c,comparison=f"{ages[i-1]}-{ages[i]} vs {ages[i]}-{ages[i+1]}",
                                          predicted_change=qs[i]-qs[i-1],observed_change=contrast,lo=limits[0],hi=limits[1]))
    for name,obj in [("observed",rows),("contrasts",contrasts),("quality",quality)]:
        df=pd.DataFrame(obj)
        df.to_csv(OUT/(name+".csv"),index=False)
        print(df.round(4).to_string(index=False))


if __name__=="__main__":
    {"predict":predict,"score":scores}[sys.argv[1]]()
