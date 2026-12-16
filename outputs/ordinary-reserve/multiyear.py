"""Use only earlier bighorn physiological transitions through repeated annual cycles."""
import hashlib
import sys
import numpy as np
import pandas as pd
from analyze import OUT, RAW, km, read_transitions

if (RAW/"pythonlibs").exists():
    sys.path.insert(0,str(RAW/"pythonlibs"))
import pyreadr

YEAR=365.25
N=8192
HORIZONS=np.arange(0,3.01,.25)


class Neighbours:
    """Cache the empirical kernel on cells with the same 20 nearest starting values."""
    def __init__(self,data):
        x=data.x.to_numpy()
        delta=data.delta.to_numpy()
        bounds=np.unique((x[:,None]+x[None,:])/2)
        middle=np.r_[bounds[0]-1,(bounds[:-1]+bounds[1:])/2,bounds[-1]+1]
        probes=np.empty(len(bounds)+len(middle))
        probes[::2]=middle
        probes[1::2]=bounds
        self.bounds=bounds
        self.values=np.zeros((len(probes),len(x)))
        self.count=np.zeros(len(probes),int)
        k=min(len(x),20)-1
        for i,p in enumerate(probes):
            ds=abs(x-p)
            sel=delta[ds<=np.partition(ds,k)[k]+1e-10]
            self.values[i,:len(sel)]=sel
            self.count[i]=len(sel)

    def sample(self,x,rng):
        pos=np.searchsorted(self.bounds,x)
        exact=(pos<len(self.bounds))&(x==self.bounds.take(pos,mode="clip"))
        row=2*pos+exact
        col=(rng.random(len(x))*self.count[row]).astype(int)
        return self.values[row,col]


def load_deer():
    def read(name):
        return pyreadr.read_r(str(RAW/("14218251_"+name+".rds")))[None]
    d=read("demographic");monthly=read("data_Survival_Monthly");f=read("data_Survival")
    subjects=d.id_yr_seas.str.split("_",expand=True)
    d["id"]=subjects[0].astype(int);d["year"]=subjects[1].astype(int)
    assert subjects[2].eq("winter").all() and not d.duplicated(["id","year"]).any()
    monthly["year"]=monthly.year.str.replace("winter","").astype(int)
    check=monthly[["new_aid","year","Age","DecFat"]].drop_duplicates()
    match=d.merge(check,left_on=["id","year"],right_on=["new_aid","year"],validate="one_to_one")
    assert len(match)==len(d) and np.allclose(match.Age_x,match.Age_y,equal_nan=True) and np.allclose(match.DecFat_x,match.DecFat_y,equal_nan=True)
    f=f.rename(columns={"new_aid":"id"})
    assert f.id.is_unique
    f["known_end"]=pd.to_datetime(f.EndDate)
    evidence=pd.to_datetime(monthly.EndDate).groupby(monthly.new_aid).max()
    f["last"]=f.known_end.fillna(f.id.map(evidence))
    f["event"]=(f.Censor.eq(0)&f.known_end.notna()).astype(int)
    f["all_deaths"]=(f.event.eq(1)|(f.known_end.notna()&f.Censor_Reason.isin(["CaptureMortality","PhysicalAccident"]))).astype(int)
    d=d.merge(f[["id","StartDate","last","event","all_deaths","CoD"]],on="id",validate="many_to_one")
    d["entry"]=pd.to_datetime((d.year+1).astype(str)+"-01-01")
    d["duration"]=(d["last"]-d.entry).dt.days
    return d[d.duration.gt(0)&(pd.to_datetime(d.StartDate)<=d.entry)].dropna(subset=["Age","DecFat"]).copy()


def simulate(d,donors):
    rows=[]
    for (year,herd),history in donors.groupby(["forecast_year","site"]):
        histories={k:g for k,g in history.groupby("phase")}
        if min(len(histories.get(season,[])) for season in ["winter","summer"])<10:continue
        kernels={key:Neighbours(g) for key,g in histories.items()}
        for animal in d[d.year==year].itertuples():
            seed=int.from_bytes(hashlib.sha256(f"{year}|{herd}|{animal.id}".encode()).digest()[:8],"big")
            rng=np.random.default_rng(seed)
            state=np.full(N,animal.DecFat,float)
            fail=np.full(N,np.inf)
            start=0.
            for _ in range(4):
                for season,span in [("winter",90.),("summer",YEAR-90.)]:
                    mask=np.isinf(fail)
                    initial=state[mask]
                    step=kernels[season].sample(initial,rng)
                    crossing=initial+step<=0
                    which=np.flatnonzero(mask)[crossing]
                    fail[which]=start-span*initial[crossing]/step[crossing]
                    state[mask]=np.minimum(100.,initial+step)
                    start+=span
            for offset in [1,17,31]:  # days from the assumed December measurement to Jan 1
                alive=fail>offset
                assert alive.any()
                prob=[np.mean(fail[alive]>offset+t*YEAR) for t in HORIZONS]
                rows.append(dict(id=animal.id,year=year,site=herd,age=animal.Age,x=animal.DecFat,
                         offset=offset,**{f"p{int(t*4)}":v for t,v in zip(HORIZONS,prob)}))
    return pd.DataFrame(rows)


def interval(g,t):
    s=km(g,t)
    if not 0<s<1:return np.nan,np.nan
    v=0.
    for u,h in g[g.duration<=t].groupby("duration"):
        n=(g.duration>=u).sum();e=h.event.sum()
        if e and n>e:v+=e/(n*(n-e))
    if not v:return np.nan,np.nan
    mid=np.log(-np.log(s));se=np.sqrt(v)/abs(np.log(s))
    return np.exp(-np.exp(mid+1.96*se)),np.exp(-np.exp(mid-1.96*se))


def main():
    d=load_deer()
    donors=read_transitions();donors=donors[donors.species=="sheep"]
    history=pd.concat([donors[donors.endkey<year*12+12].assign(forecast_year=year)
                       for year in sorted(d.year.unique())],ignore_index=True)
    pred=simulate(d[["id","year","DecFat","Age"]],history)
    pred.to_csv(OUT/"deer_annual_predictions.csv",index=False)
    evidence=d[["id","year","duration","event","all_deaths","CoD"]]
    p=pred.merge(evidence,on=["id","year"],validate="many_to_one")
    rows=[]
    for support in ["available","same_animals"]:
        data=p
        if support=="same_animals":
            data=p[p.groupby(["id","year","offset"]).site.transform("nunique")==3]
        for (site,offset),part in data.groupby(["site","offset"]):
            for age in ["all",4.5,5.5,6.5,7.5,8.5,9.5,10.5]:
                if offset!=17 and age!=6.5:continue
                a=(part if age=="all" else part[part.age==age]).sort_values(["year","id"]).drop_duplicates("id")
                if a.empty:continue
                for entry,g in [("pooled",a),*a.groupby("year")]:
                    if entry!="pooled" and (age!=6.5 or offset!=17):continue
                    for j,t in enumerate(HORIZONS):
                        days=t*YEAR
                        lo,hi=interval(g,days)
                        rows.append(dict(support=support,donor=site,offset=offset,age=age,
                                 entry_year=entry,years=t,n=len(g),at_risk=int((g.duration>=days).sum()),
                                 deaths=int(g.loc[g.duration<=days,"event"].sum()),
                                 pred=g[f"p{j}"].mean(),obs=km(g,days),ci_low=lo,ci_high=hi,
                                 obs_all_deaths=km(g.assign(event=g.all_deaths),days)))
    scores=pd.DataFrame(rows);scores.to_csv(OUT/"deer_age_curve.csv",index=False)
    print(scores[(scores.support=="same_animals")&(scores.offset==17)&(scores.age==6.5)&
                 (scores.entry_year=="pooled")&(scores.years.isin([1,2,3]))][
                 ["donor","years","n","at_risk","deaths","pred","obs","ci_low","ci_high"]].round(3).to_string(index=False))


if __name__=="__main__":
    main()
