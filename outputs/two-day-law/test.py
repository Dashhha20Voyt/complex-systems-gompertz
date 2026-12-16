"""Reproduce the two-species test. Python, pandas and numpy; no network needed."""
from pathlib import Path
import sys
import hashlib
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else OUT.parent/"reserve-selection-balance"
if not (source/"mouse_panel.csv.gz").exists():
    source = OUT
models = ["donor_all","anchor_only","cross_age_specific","cross_frozen"]
panels, checks, coverage = {}, [], []
for sp in ["plant","mouse"]:
    file = source/f"{sp}_panel.csv.gz"
    x = pd.read_csv(file,float_precision="round_trip")
    assert not x.duplicated(["id","t"]).any() and x.groupby("id").cluster.nunique().max()==1
    valid=x.age.notna() & x.current.notna()
    coverage.append(dict(species=sp,rows=len(x),individuals=x.id.nunique(),retained=valid.sum(),
        no_age=int(x.age.isna().sum()),no_measure=int(x.current.isna().sum()),
        unknown_outcome=int(x.loc[valid,"y"].isna().sum()),sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
    x=x[valid].copy()
    x["age_group"]=np.select([x.age.le(2),x.age.eq(3)],["young","mid"],default="old") if sp=="plant" else x.age.map({450:"young",600:"mid1",750:"mid2",900:"old"})
    x["setting"]=x.t.astype(str) if sp=="plant" else x.env
    panels[sp]=x

def cut(sp, frame):
    return frame.loc[frame.t==2014,"current"].median() if sp=="plant" else .80

def odds_source(sp):
    x=panels[sp].dropna(subset=["y"]).copy()
    x["D"]=x.current<=cut(sp,panels[sp])
    num=den=0.
    informative=0
    for _,g in x.groupby(["cluster","setting","age_group"]):
        d=g[g.D].y
        h=g[~g.D].y
        if not len(d) or not len(h):continue
        if g.y.nunique()>1: informative+=1
        num+=d.sum()*(len(h)-h.sum())/len(g)
        den+=(len(d)-d.sum())*h.sum()/len(g)
    return (num+.5)/(den+.5),num,den,informative

def odds_risk(q,theta):
    return theta*q/(1-q+theta*q)

def smooth(y):
    return (y.sum()+.5)/(y.count()+1) if y.count() else np.nan

odds = {sp:odds_source(sp) for sp in panels}
pd.DataFrame.from_dict(odds,orient="index",columns=["odds_ratio","numerator","denominator","informative_strata"]).rename_axis("species").to_csv(OUT/"source_odds.csv")
records=[]
for sp,frame in panels.items():
    theta=odds["plant" if sp=="mouse" else "mouse"][0]
    for hold,target in frame.groupby("cluster"):
        donor=frame[frame.cluster!=hold].copy()
        assert not set(target.id)&set(donor.id)
        threshold=cut(sp,donor)
        target=target.copy()
        donor["D"]=donor.current<=threshold
        target["D"]=target.current<=threshold
        for (setting,age),g in target[target.age_group.isin(["young","old"])].groupby(["setting","age_group"]):
            in_env=donor[donor.setting==setting]
            here=in_env[in_env.age_group==age]
            h=smooth(here.loc[~here.D,"y"])
            h0=smooth(in_env.loc[(~in_env.D)&(in_env.age_group=="young"),"y"])
            all_risk=smooth(here.y)
            for row in g.itertuples():
                records.append(dict(species=sp,cluster=hold,setting=setting,age=age,id=row.id,
                    D=row.D,y=row.y,n_anchor=here.loc[~here.D,"y"].count(),cut=threshold,
                    donor_all=all_risk,anchor_only=h,
                    cross_age_specific=odds_risk(h,theta) if row.D else h,
                    cross_frozen=odds_risk(h0,theta) if row.D else h0))
p=pd.DataFrame(records)
p.to_csv(OUT/"forecasts.csv",index=False)
comparisons=[]
for group,g in p.groupby(["species","cluster","setting"]):
    if set(g.age)!={"young","old"} or g[models].isna().any().any():continue
    stats={}
    for age,a in g.groupby("age"):
        known=a.y.dropna()
        if known.empty:break
        stats[age]={"observed":known.mean(),"min":known.sum()/len(a),
            "max":(known.sum()+len(a)-len(known))/len(a),"n":len(a),"events":known.sum(),
            **a[models].mean().to_dict()}
    if len(stats)!=2:continue
    young,old=stats["young"],stats["old"]
    comparisons.append(dict(zip(["species","cluster","setting"],group))|
        {k:old[k]-young[k] for k in ["observed",*models]}|
        dict(missing_lo=old["min"]-young["max"],missing_hi=old["max"]-young["min"],
             n_young=young["n"],n_old=old["n"],events_young=young["events"],events_old=old["events"]))
c=pd.DataFrame(comparisons)
c.to_csv(OUT/"age_contrasts.csv",index=False)
rng=np.random.default_rng(20261216)
def labels(v):return np.where(v>.02,1,np.where(v<-.02,-1,0))
scores=[]
for sp,g in c.groupby("species"):
    scored=p[p.species==sp].merge(g[["cluster","setting"]],on=["cluster","setting"]).dropna(subset=["y"])
    clusters=sorted(g.cluster.unique())
    multiplicity=rng.multinomial(len(clusters),np.full(len(clusters),1/len(clusters)),size=5000)
    for model in models:
        loss=(g[model]-g.observed).abs()
        diff=loss-(g.donor_all-g.observed).abs()
        totals=pd.DataFrame({"cluster":g.cluster,"diff":diff}).groupby("cluster")["diff"].agg(["sum","count"]).reindex(clusters)
        draws=(multiplicity@totals["sum"])/(multiplicity@totals["count"])
        scores.append(dict(species=sp,model=model,groups=len(g),clusters=len(clusters),
            at_risk=len(scored),n_individuals=scored.id.nunique(),events=scored.y.sum(),
            young_n=g.n_young.sum(),old_n=g.n_old.sum(),mean_predicted_change=g[model].mean(),
            mean_observed_change=g.observed.mean(),mae=loss.mean(),difference_mae=diff.mean(),
            diff_lo=np.quantile(draws,.025),diff_hi=np.quantile(draws,.975),
            brier=((scored[model]-scored.y)**2).mean(),correct_classes=(labels(g[model])==labels(g.observed)).sum(),
            raw_increase=(labels(g.observed)==1).sum(),raw_decrease=(labels(g.observed)==-1).sum(),
            raw_flat=(labels(g.observed)==0).sum()))
pd.DataFrame(scores).to_csv(OUT/"scores.csv",index=False)
pd.DataFrame(coverage).to_csv(OUT/"coverage.csv",index=False)

def feasible(py,po,qy):
    """Sharp extrema over q_H,q_D in [0,1] at the stated young marginal."""
    low=np.full_like(qy,-1.)
    high=np.ones_like(qy)
    py,po,qy=np.broadcast_arrays(py,po,qy)
    nonzero=py>0
    below=py<1
    low[nonzero]=np.maximum(low[nonzero],(qy[nonzero]-1)/py[nonzero])
    high[nonzero]=np.minimum(high[nonzero],qy[nonzero]/py[nonzero])
    low[below]=np.maximum(low[below],-qy[below]/(1-py[below]))
    high[below]=np.minimum(high[below],(1-qy[below])/(1-py[below]))
    x=qy+(po-py)*low
    y=qy+(po-py)*high
    return np.minimum(x,y),np.maximum(x,y)

bounds=[]
for sp,x in panels.items():
    x=x[x.age_group.isin(["young","old"])].copy()
    x["D"]=(x.current<=cut(sp,panels[sp])).astype(int)
    x["known"]=x.y.notna().astype(int)
    x["events"]=x.y.fillna(0)
    x["N"]=1
    cs=sorted(x.cluster.unique())
    terms=["D","known","events","N"]
    boot=np.vstack([np.ones(len(cs)),rng.multinomial(len(cs),np.full(len(cs),1/len(cs)),size=5000)])
    across=[]
    for setting,g in x.groupby("setting"):
        t={}
        for age in ["young","old"]:
            z=g[g.age_group==age].groupby("cluster")[terms].sum().reindex(cs,fill_value=0)
            d,known,events,n=(boot@z.to_numpy()).T
            assert (n>0).all() and (known>0).all()
            t[age]=(d/n,events/n,(events+n-known)/n,events/known)
        py,qyl,qyh,qy=t["young"];po,qol,qoh,qo=t["old"]
        lower=feasible(py,po,qyl)[0];upper=feasible(py,po,qyh)[1]
        v=np.stack([py,po,qy,qo,lower,upper,qol-upper,lower-qoh],axis=1)
        across.append(v)
        bounds.append([sp,setting,*v[0],np.nan,np.nan,np.nan,np.nan])
    avg=np.mean(across,axis=0)
    # A positive old_lower - predicted_upper certifies that a state risk must rise.
    bounds.append([sp,"equal_settings",*avg[0],*np.quantile(avg[1:,-2],[.025,.975]),
        *np.quantile(avg[1:,-1],[.025,.975])])
pd.DataFrame(bounds,columns=["species","environment","D_young","D_old","q_young","q_old",
    "old_min_fixed","old_max_fixed","excess_above","excess_below","above_lo","above_hi","below_lo","below_hi"]).to_csv(OUT/"sharp_bounds.csv",index=False)
print(pd.DataFrame(scores)[["species","model","groups","mean_predicted_change","mean_observed_change","mae","brier","correct_classes"]].round(4).to_string(index=False))
print("Source odds",odds)
print(pd.read_csv(OUT/"sharp_bounds.csv").query("environment=='equal_settings'").round(4).to_string(index=False))
