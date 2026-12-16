"""Fit two constant-diet controls; score the previously unused switch cages."""
from pathlib import Path
import sys, hashlib
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else OUT.parents[1]/"work/dataset-choices/20.04.17.panel.longswitch.csv"
raw=pd.read_csv(source)
keys=["Genotype","Cage"]
data=raw.groupby(keys+["Treatment","Age","Diet"]).Dead.agg(["size","sum"]).reset_index()
assert not data.duplicated(keys+["Age"]).any()
data["t"]=data.Age-data.groupby(keys).Age.transform("min")
assert (data.t%2==0).all()
times=np.arange(0,int(data.t.max())+1,2)
steps=np.arange(2,times[-1]+1,2)
def km(n,d):
    return np.cumprod(1-np.divide(d,n,out=np.zeros_like(n,dtype=float),where=n>0))
def curve(n,d):
    s=km(n,d)
    last=np.flatnonzero(n>0)[-1]
    return times[:last+1],s[:last+1]
def at(tau,grid,level):
    return np.interp(tau,grid,level,left=np.nan,right=np.nan)
def inverse(p,t,s):
    if p>s[0] or p<s[-1]: return np.nan
    j=np.flatnonzero(s<=p)[0]
    if j==0 or s[j]==p:return t[j]
    return t[j-1]+(s[j-1]-p)/(s[j-1]-s[j])*(t[j]-t[j-1])
def cond(t,s,x,u):
    start=at(x,t,s)
    if not start>0:return np.full(np.shape(u),np.nan)
    return 1-at(x+u,t,s)/start

def controls(cages,idx):
    n,d=cages[idx].sum(0)
    return curve(n,d)

rng=np.random.default_rng(41309)
pred,cal,draws,quality=[],[],[],[]
for gt,frame in data.groupby("Genotype"):
    arr={"A":[],"B":[],"switch":[]}
    starts=[]; ids=[]
    for cage,vis in frame.groupby("Cage"):
        vis=vis.sort_values("t")
        seq=tuple(vis.loc[vis.Diet.ne(vis.Diet.shift()),"Diet"])
        if seq==(8,): group="B"
        elif seq==(8,2): group="A"
        else:
            assert seq==(8,2,8)
            group="switch"
        assert (vis.Treatment.iloc[0]=="2-8")==(group=="switch")
        z=vis.set_index("t")[["size","sum"]].reindex(times,fill_value=0).to_numpy().T.copy()
        # t=0 is the first shared rich-diet visit, the origin of the diet contrast.
        z[1,0]=0
        arr[group].append(z)
        if group=="switch":
            t0=vis.loc[vis.Diet==2,"t"].max()
            first_rich=vis.loc[(vis.t>t0)&(vis.Diet==8),"t"].min()
            assert first_rich==t0+2
            starts.append(t0); ids.append(cage)
    arr={k:np.array(v) for k,v in arr.items()}
    starts=np.array(starts)
    def fitted(ia,ib):
        ta,sa=controls(arr["A"],ia); tb,sb=controls(arr["B"],ib)
        return ta,sa,tb,sb,inverse(.5,tb,sb)/inverse(.5,ta,sa)
    ta,sa,tb,sb,c=fitted(np.arange(len(arr["A"])),np.arange(len(arr["B"])))
    assert np.isfinite(c)
    qs=[.75,.50,.25]
    cal.append([gt,len(arr["A"]),len(arr["B"]),inverse(.5,ta,sa),inverse(.5,tb,sb),c,
                *[inverse(q,tb,sb)/inverse(q,ta,sa) for q in qs]])
    for i,(start,cage) in enumerate(zip(starts,ids)):
        n,d=arr["switch"][i]
        take=times>start
        nn,dd=n[take],d[take]
        last=np.flatnonzero(nn>0)[-1]
        observed=1-km(nn,dd)
        # Only extend empirical failure beyond the last event if everyone has died.
        observed[last+1:]=1 if observed[last]==1 else np.nan
        clock=cond(tb,sb,c*start,steps)
        calendar=cond(tb,sb,start,steps)
        stay=cond(ta,sa,start,steps)
        equiv=inverse(at(start,ta,sa),tb,sb)
        mapped=cond(tb,sb,equiv,steps)
        for u,o,cl,ch,st,mp in zip(steps,observed,clock,calendar,stay,mapped):
            if np.isfinite(o):
                pred.append([gt,cage,start,u,nn[0],dd[0],o,cl,ch,st,mp])
        quality.append([gt,cage,start,c*start,equiv,nn[0],dd[0]])
    # Bootstrap the primary two-day gap: both controls and switch cages resampled
    # independently within intervention and genotype; all 11 genotypes are fixed.
    nd=arr["switch"][np.arange(len(starts)),:,starts//2+1]
    prob=nd[:,1]/nd[:,0]
    samples=[]
    for _ in range(1200):
        ia=rng.integers(len(arr["A"]),size=len(arr["A"]))
        ib=rng.integers(len(arr["B"]),size=len(arr["B"]))
        it=rng.integers(len(starts),size=len(starts))
        ta1,sa1,tb1,sb1,c1=fitted(ia,ib)
        x=c1*starts[it]; p0=at(x,tb1,sb1); p2=at(x+2,tb1,sb1)
        with np.errstate(divide="ignore",invalid="ignore"):
            samples.append(np.mean(prob[it]-(1-p2/p0)))
    draws.append(samples)

p=pd.DataFrame(pred,columns=["genotype","cage","t0","days","at_first_visit","first_deaths","observed","clock","rich_same_age","stay_restricted","survival_matched"])
p.to_csv(OUT/"curves.csv",index=False)
cal=pd.DataFrame(cal,columns=["genotype","n_restricted_cages","n_rich_cages","median_restricted","median_rich","c","c_at_S75","c_at_S50","c_at_S25"])
cal.to_csv(OUT/"controls.csv",index=False)
rows=[]
for u,g in p.groupby("days"):
    common=g.dropna(subset=["observed","clock","rich_same_age","stay_restricted","survival_matched"])
    if common.empty:continue
    means=common.groupby("genotype")[["observed","clock","rich_same_age","stay_restricted","survival_matched"]].mean()
    rows.append(dict(days=u,genotypes=len(means),cages=len(common),
        undershoot=int((means.observed>means.clock).sum()),gap=(means.observed-means.clock).mean(),
        **means.mean().to_dict()))
report=pd.DataFrame(rows)
report.to_csv(OUT/"horizons.csv",index=False)
dd=np.mean(np.array(draws),axis=0); dd=dd[np.isfinite(dd)]
print("Source SHA256",hashlib.sha256(source.read_bytes()).hexdigest())
print(report[report.days.isin([2,4,8,14])].round(4).to_string(index=False))
print("Bootstrap mean discrepancy day 2; valid",len(dd),np.quantile(dd,[.025,.975]))
print("c range",cal.c.min(),cal.c.max())
print("First two days deaths and at risk",p[p.days==2][["first_deaths","at_first_visit"]].sum().to_dict())
print("Poorly timed count for t0+2 comparisons excluding genotype 853",p[(p.days==2)&(p.genotype!=853)].groupby("genotype")[["observed","clock"]].mean().mean().to_dict())
