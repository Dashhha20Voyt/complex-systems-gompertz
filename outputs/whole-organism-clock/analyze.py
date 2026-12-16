"""Leave a species out everywhere. All age coordinates and elapsed times are in years."""
from pathlib import Path
import hashlib
import json
import runpy
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri
from scipy.optimize import minimize_scalar

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
SABAH = ROOT / "work/whole-clock-20261216/intensive.csv"
DUKE = ROOT / "work/family-traits"
KEY = ["series","env","sp"]
YEAR = 365.25
audit = {}


def trait_id(key):
    return hashlib.sha256(("whole-clock-v1|" + key).encode()).digest()[0] < 128


def characteristics(size, speed):
    size = np.asarray(size, dtype=float)
    speed = np.asarray(speed, dtype=float)
    ok = np.isfinite(size) & (size > 0) & np.isfinite(speed)
    z = np.log(size[ok])
    q25,q75=np.quantile(size[ok],[.25,.75]) if len(z) else (np.nan,np.nan)
    return dict(n_trait=len(z), m=z.mean() if len(z) else np.nan,
                s=z.std(ddof=1) if len(z)>1 else np.nan,
                raw_size_iq_ratio=q75/q25,
                v=float(np.median(speed[ok])) if ok.any() else np.nan)


def plant(canopy=False):
    d=pd.read_csv(SABAH)
    d=d[d["O.N"].eq("O")].copy()
    d["id"]=d[["pl","li","po"]].astype(str).agg("-".join,axis=1)
    assert not d.duplicated(["id","sample"]).any()
    # A planting position reused with another species/date cannot identify the original.
    d["plantingdate"]=pd.to_datetime(d.plantingdate)
    d["date"]=pd.to_datetime(d.surveydate)
    d["sp"]=d.genus_species.str.replace("_"," ",regex=False)
    d["env"]="plot "+d.pl.astype(str)
    d["L"]=d[["diam1","diam2"]].mean(axis=1,skipna=False).where(d[["diam1","diam2"]].min(axis=1)>0)
    d["state"]=d.survival.map({"yes":1.,"no":0.})
    baseline=d[d["sample"].eq(2) & d.date.dt.year.eq(2004) & d.state.eq(1)].set_index("id")
    first=d[d["sample"].eq(1)].set_index("id")
    baseline["is_trait"]=[trait_id("tree-"+i) for i in baseline.index]
    age_at_start=(baseline.date-baseline.plantingdate).dt.days/YEAR
    wide=d.pivot(index="id",columns="sample",values="state").reindex(baseline.index)
    spwide=d.pivot(index="id",columns="sample",values="sp").reindex(baseline.index)
    plantwide=d.pivot(index="id",columns="sample",values="plantingdate").reindex(baseline.index)
    mismatch=spwide.ne(baseline.sp,axis=0)&spwide.notna() | (plantwide.ne(baseline.plantingdate,axis=0)&plantwide.notna())
    dwide=d.pivot(index="id",columns="sample",values="date").reindex(baseline.index)
    # Respect real timing. Absence and undated records establish no status.
    wide=wide.where(dwide.notna())
    for w in range(3,11):
        wide.loc[dwide[w].le(baseline.date) | mismatch.loc[:,2:w].any(axis=1),w]=np.nan
    post=wide.loc[:,3:10]
    contradictory=post.eq(1) & post.eq(0).cummax(axis=1)
    # Treat a no followed by a yes as ambiguous from the first disputed no.
    bad=contradictory.any(axis=1)
    wide.loc[bad,3:10]=post[bad].mask(post[bad].eq(0).cummax(axis=1))
    audit["trees"]=dict(source_rows=len(d),baseline_alive=len(baseline),disputed_histories=int(bad.sum()),
                       identity_changes=int(mismatch.loc[:,2:].any(axis=1).sum()),
                       baseline_years_since_planting=age_at_start.quantile([0,.5,1]).tolist())
    base=baseline.join(first[["date","L","sp","plantingdate","state"]],rsuffix="_first")
    if canopy:
        readings=base[["DN","DE","DS","DW"]].apply(pd.to_numeric,errors="coerce").mean(axis=1,skipna=False)
        plot_median=readings.groupby(base.env).transform("median")
        base=base.loc[readings.notna()].copy()
        base["env"] += np.where(readings.loc[base.index]<=plot_median.loc[base.index]," | low"," | high")
    gap=(base.date-base.date_first).dt.days/YEAR
    base["speed"]=((base.L-base.L_first)/gap).where(gap.ge(60/YEAR)&base.sp.eq(base.sp_first)&
                 base.plantingdate.eq(base.plantingdate_first)&base.state_first.eq(1))
    # A plot uses one census calendar for all species. No death counts define that calendar.
    schedule={}
    for env, group in base.groupby("env"):
        for w in range(3,11):
            dt=(dwide.loc[group.index,w]-group.date).dt.days/YEAR
            usable=dt[dt.gt(0)]
            if len(usable):
                schedule[(env,w)]=usable.median()
    traits, rows, quant = [],[],[]
    for (env,sp),group in base.groupby(["env","sp"]):
        phys=group[group.is_trait]
        test=group[~group.is_trait]
        k=dict(series="tree",env=env,sp=sp)
        traits.append(dict(**k,n_test=len(test),**characteristics(phys.L,phys.speed)))
        if test.empty:
            continue
        times=[0.]; lower=[1.]; upper=[1.]
        for w in range(3,11):
            if (env,w) not in schedule:
                continue
            states=wide.loc[test.index]
            alive=states.loc[:,w:10].eq(1).any(axis=1)
            dead=states.loc[:,3:w].eq(0).any(axis=1)
            assert not (alive & dead).any()
            n=len(test); lo=alive.mean(); hi=1-dead.mean();t=schedule[(env,w)]
            assert t>times[-1]
            times.append(t); lower.append(lo); upper.append(hi)
            rows.append(dict(**k,visit=w,t=t,lo=lo,hi=hi,obs=(lo+hi)/2,
                             usable=(hi-lo<=.1000001),n=n,known=int(alive.sum()+dead.sum())))
        for prob in [.25,.5,.75]:
            cutoff=1-prob
            # Lower and upper bounds on time to this quantile, including right-censoring.
            tl=max((t for t,val in zip(times,lower) if val>cutoff),default=0.)
            tu=min((t for t,val in zip(times,upper) if val<=cutoff),default=np.inf)
            quant.append(dict(**k,prob=prob,ql=tl,qu=tu))
    return traits,rows,quant


def survival_table(time,event):
    ordered=pd.DataFrame({"t":time,"event":np.asarray(event,int)}).groupby("t").event.agg(["sum","size"])
    ordered["risk"]=len(time)-ordered["size"].cumsum().shift(fill_value=0)
    ordered["surv"]=(1-ordered["sum"]/ordered.risk).cumprod()
    return ordered


def animals():
    taxa=runpy.run_path(str(ROOT/"outputs/family-traits/known_age.py"))["TAXA"]
    a=pd.read_csv(next(DUKE.glob("DataRecord_2*")),encoding="latin1",dtype={"DLC_ID":str})
    w=pd.read_csv(next(DUKE.glob("DataRecord_3*")),encoding="latin1",low_memory=False,
                  dtype={"DLC_ID":str},usecols=["DLC_ID","AgeAtWt_d","Weight_g"])
    a=a[a.Birth_Institution.eq("Duke Lemur Center")&a.Estimated_DOB.isna()&a.Hybrid.eq("N")&
        a.Sex.eq("F")&a.Taxon.isin(taxa)].copy()
    a["dob"]=pd.to_datetime(a.DOB,format="%d%b%Y",errors="coerce")
    a["dod"]=pd.to_datetime(a.DOD,format="%d%b%Y",errors="coerce")
    a["end"]=a.AgeMax_LiveOrDead_y.where(a.dod.isna(),(a.dod-a.dob).dt.days/YEAR)
    a=a[a.end.ge(0)&a.dob.notna()].copy()
    a["event"]=a.dod.notna()
    a["sp"]=a.Taxon.map({k:v[0] for k,v in taxa.items()})
    a["env"]=np.where(a.dob.dt.year<1990,"Duke <1990","Duke 1990+")
    a["id"]=a.DLC_ID.str.strip().str.lstrip("0");assert a.id.is_unique
    a["is_trait"]=[trait_id("primate-"+i) for i in a.id]
    w["id"]=w.DLC_ID.str.strip().str.lstrip("0")
    w=w[w.id.isin(a.loc[a.is_trait,"id"])&w.Weight_g.gt(0)].copy()
    w["L"]=np.cbrt(w.Weight_g)
    f=w[w.AgeAtWt_d.between(15,120)].groupby("id")[["L","AgeAtWt_d"]].median()
    s=w[w.AgeAtWt_d.between(180,365)].groupby("id")[["L","AgeAtWt_d"]].median()
    obs=s.join(f,rsuffix="_first",how="inner")
    obs["speed"]=(obs.L-obs.L_first)/((obs.AgeAtWt_d-obs.AgeAtWt_d_first)/YEAR)
    traits, rows, quant = [],[],[]
    audit["primates"]=dict(individuals=len(a),independent_growth_pairs=len(obs),
                          exact_dob=True,posttransfer_environment_observed=False)
    for (env,sp),group in a.groupby(["env","sp"]):
        phys=obs[obs.index.isin(group.id)]
        for series,start in [("primate",1.),("primate_birth",0.)]:
            h=group[~group.is_trait & (group.end.ge(0) if start==0 else group.end.gt(start))]
            k=dict(series=series,env=env,sp=sp)
            traits.append(dict(**k,n_test=len(h),**characteristics(phys.L,phys.speed)))
            if h.empty:
                continue
            time=h.end-start; km=survival_table(time,h.event)
            for t in (1.,3.,5.,10.):
                prior=km[km.index<=t]
                obsval=prior.surv.iloc[-1] if len(prior) else 1.
                nrisk=int((time>=t).sum())
                rows.append(dict(**k,visit=int(t),t=t,obs=obsval,lo=obsval,hi=obsval,n=len(h),
                                 known=nrisk,usable=nrisk>=3 or obsval==0.))
            for prob in [.25,.5,.75]:
                crossed=km[km.surv<=1-prob]
                reliable=crossed[(crossed.risk>=3)|(crossed.surv==0)]
                if len(reliable) and reliable.index[0]==crossed.index[0]:
                    ql=qu=reliable.index[0]
                else:
                    prior=km[(km.surv>1-prob)&(km.risk>=3)]
                    ql=prior.index.max() if len(prior) else 0.
                    qu=reliable.index[0] if len(reliable) else np.inf
                quant.append(dict(**k,prob=prob,ql=ql,qu=qu))
    return traits,rows,quant


def cv(series,tr,r,q):
    tr=tr[(tr.series==series)&tr.eligible].copy()
    r=r[(r.series==series)&r.usable].merge(tr,on=KEY,validate="many_to_one")
    predictions=[]; parameters=[]
    for sp in sorted(tr.sp.unique()):
        donors=r[r.sp!=sp]
        for cell in tr[tr.sp==sp].itertuples():
            e=cell.env
            d=donors[donors.env==e].copy()
            if d.sp.nunique()<3:
                continue
            assert sp not in set(d.sp)
            weights=1/d.groupby("sp").t.transform("size")
            def fit_sd(shape):
                sds=np.asarray(shape)
                def loss(log_k):
                    pred=ndtr((log_k+d["lt"].to_numpy()-np.log(d.t.to_numpy()))/sds)
                    return np.average((pred-d.obs.to_numpy())**2,weights=weights)
                # Grid then local polish to handle flat tails/non-convex objectives.
                grid=np.linspace(-10,10,101); vals=[loss(k) for k in grid]
                i=int(np.argmin(vals));left,right=grid[max(0,i-1)],grid[min(100,i+1)]
                opt=minimize_scalar(loss,bounds=(left,right),method="bounded")
                return float(opt.x)
            common_s=d.drop_duplicates("sp").s.mean()
            lk=fit_sd(d.s)
            lk_pooled=fit_sd(common_s)
            baselines=d.groupby("visit").agg(baseline=("obs","mean"),donor_species=("sp","nunique"))
            pars=dict(series=series,sp=sp,env=e,n_trait=cell.n_trait,n_test=cell.n_test,
                      clock_geom_years=np.exp(cell.lt),log_size_sd=cell.s,kappa=np.exp(lk),
                      median_pred=np.exp(lk+cell.lt),q75_over_q25=np.exp(2*ndtri(.75)*cell.s),
                      donors=d.sp.nunique(),kappa_at_search_edge=abs(lk)>9.99)
            parameters.append(pars)
            target=r[(r.sp==sp)&(r.env==e)]
            for target_row in target.itertuples():
                if target_row.visit not in baselines.index or baselines.at[target_row.visit,"donor_species"]<3:
                    continue
                z=dict(series=series,sp=sp,env=e,visit=target_row.visit,t=target_row.t,
                       obs=target_row.obs,lo=target_row.lo,hi=target_row.hi,n=target_row.n,
                       known=target_row.known)
                log_t=np.log(z["t"])
                z.update(clock=ndtr((lk+cell.lt-log_t)/cell.s),
                         unity=ndtr((cell.lt-log_t)/cell.s),
                         scale_only=ndtr((lk_pooled+cell.lt-log_t)/common_s),
                         environment=float(baselines.at[target_row.visit,"baseline"]))
                predictions.append(z)
    return pd.DataFrame(predictions),pd.DataFrame(parameters)


def main():
    pt,pr,pq=plant();at,ar,aq=animals()
    tr=pd.DataFrame(pt+at);r=pd.DataFrame(pr+ar);q=pd.DataFrame(pq+aq)
    tr["eligible"]=(tr.n_trait>=5)&(tr.n_test>=8)&(tr.v>0)&(tr.s>0)
    tr["lt"]=tr.m-np.log(tr.v.where(tr.v>0))
    tr.to_csv(OUT/"physiology.csv",index=False)
    r.to_csv(OUT/"observations.csv",index=False)
    results=[cv(s,tr,r,q) for s in ["tree","primate","primate_birth"]]
    pred=pd.concat([res[0] for res in results],ignore_index=True)
    params=pd.concat([res[1] for res in results],ignore_index=True)
    pred.to_csv(OUT/"predictions.csv",index=False)
    params.to_csv(OUT/"parameters.csv",index=False)
    qq=q.merge(params,on=KEY,validate="many_to_one")
    qq["predicted"]=qq.median_pred*np.exp(ndtri(qq.prob)*qq.log_size_sd)
    qq.to_csv(OUT/"quantiles.csv",index=False)
    names=["clock","environment","unity","scale_only"]
    errors=pred[KEY].copy()
    for name in names:
        errors[name]=(pred[name]-pred.obs).abs()
    errors["within5"]=(errors.clock<=.05).astype(float)
    errors["best_possible_error"]=np.maximum.reduce([pred.lo-pred.clock,pred.clock-pred.hi,np.zeros(len(pred))])
    errors["worst_possible_error"]=np.maximum((pred.clock-pred.lo).abs(),(pred.clock-pred.hi).abs())
    cell=errors.groupby(KEY).mean().reset_index()
    sp=cell.groupby(["series","sp"]).mean(numeric_only=True).reset_index()
    sp.to_csv(OUT/"species_errors.csv",index=False)
    cell.groupby(["series","env"]).mean(numeric_only=True).to_csv(OUT/"environment_errors.csv")
    summary=sp.groupby("series").mean(numeric_only=True)
    summary["species"]=sp.groupby("series").size()
    summary["wins"]=sp.assign(win=sp.clock<sp.environment).groupby("series").win.sum()
    summary["cells"]=cell.groupby("series").size()
    summary["rows"]=pred.groupby("series").size()
    used=pred[KEY].drop_duplicates().merge(params,on=KEY)
    summary["tested_individuals"]=used.groupby("series").n_test.sum()
    summary["trait_individuals"]=used.groupby("series").n_trait.sum()
    summary.to_csv(OUT/"summary.csv")
    (OUT/"audit.json").write_text(json.dumps(audit,indent=2),encoding="utf-8")
    print(summary.round(4).to_string())


if __name__=="__main__":
    main()
