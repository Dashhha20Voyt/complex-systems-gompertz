"""Leave a plant plot or mouse cohort out before calibrating the reserve model.
Run inside the project with Python, pandas, NumPy and SciPy.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit, logit

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
sys.path.insert(0,str(ROOT/"outputs/fi-stop-test"))


def plants():
    folder = ROOT/"work/plantago-baden-source"
    raw = pd.read_csv(folder/"PL_DEM.csv")
    age = pd.read_csv(folder/"PL_TRA.csv").set_index(["fID3T","Yr3TS"])
    frames=[]
    for k in range(3):
        x=raw[raw[f"ALIVE_{14+k}"].eq(1)].copy()
        def size(j):
            return x[f"T{j}_Leaf_g"]*x[f"T{j}_Leaf_max"]
        def outcome(j):
            return 1-x[f"ALIVE_{14+j}"]
        rec=pd.DataFrame(dict(id=x.fID,cluster=x.PlotNum,env="field",t=2014+k,
                              current=size(k),next=size(k+1),y=outcome(k+1)))
        rec["ynext"]=outcome(k+2).where(outcome(k+1).eq(0)) if k<2 else np.nan
        rec["age"]=age.xs(f"Y{14+k}{15+k}",level="Yr3TS").AgebT.reindex(x.fID).to_numpy()
        frames.append(rec)
    return pd.concat(frames,ignore_index=True)


def mice():
    from drido_weight import source_tables
    weights,info=source_tables()
    weights=weights[weights.age.ge(180)].sort_values(["MouseID","age"]).copy()
    group=weights.groupby("MouseID",sort=False)
    weights["reserve"]=weights.weight/group.weight.cummax()
    weights["count"]=group.cumcount()+1
    frames=[]
    for t in (450,600,750,900):
        def measured(day):
            x=weights[weights.age.between(day-14,day) & weights["count"].ge(3)]
            return x.drop_duplicates("MouseID",keep="last").set_index("MouseID").reserve
        def outcome(x,start):
            event=x.Died & x.COE.ne("Missing (MSG)")
            death=event & x.SurvDays.le(start+60)
            known=death | x.SurvDays.ge(start+60)
            return death.astype(float).where(known)
        x=info[info.SurvDays.gt(t)].set_index("MouseID")
        y=outcome(x,t)
        frames.append(pd.DataFrame(dict(id=x.index,cluster=x.Cohort,env=x.Diet,t=t,
                         current=measured(t).reindex(x.index),next=measured(t+60).reindex(x.index),
                         y=y,ynext=outcome(x,t+60).where(y.eq(0)),age=t)).reset_index(drop=True))
    return pd.concat(frames,ignore_index=True)


def prob(success,n):
    return (success+.5)/(n+1)


def year_shift(first,second):
    # Estimate the period change at fixed initial reserve, plot and age band.
    # Other plots' contemporary outcomes are allowed only for this period term.
    cols=["cluster","ageband","D"]
    a=first.groupby(cols).y.agg(["sum","count"])
    b=second.groupby(cols).y.agg(["sum","count"])
    tab=a.join(b,lsuffix="0",rsuffix="1",how="inner")
    shifts=[]
    for state in (0,1):
        u=tab.xs(state,level="D")
        w=u.count0*u.count1/(u.count0+u.count1)
        r0=np.average(u.sum0/u.count0,weights=w)
        r1=np.average(u.sum1/u.count1,weights=w)
        # Half-event correction only for the two standardized marginal logits.
        n=w.sum()
        shifts.append(logit(prob(r1*n,n))-logit(prob(r0*n,n)))
    return np.array(shifts)


def estimate(a,test,shifts):
    q,move,mvlo,mvhi=[],[],[],[]
    for state in (0,1):
        x=a[a.D==state]
        if x.y.count()==0: raise ValueError("No reference risk for this state")
        q.append(prob(x.y.sum(),x.y.count()))
        live=x[x.y.eq(0)]
        measured=live.E.dropna()
        changes=measured.ne(state).sum()
        move.append(prob(changes,len(measured)))
        mvlo.append(prob(changes,len(live)))
        mvhi.append(prob(changes+len(live)-len(measured),len(live)))
    q=np.array(q)
    p=test.D.mean()
    q0=(1-p)*q[0]+p*q[1]
    ps=p*(1-q[1])/(1-q0)
    gap=q[1]-q[0]
    select=-p*(1-p)*gap**2/(1-q0)
    def balance(loss,repair):
        pn=ps+(1-ps)*loss-ps*repair
        move_effect=gap*(pn-ps)
        env_delta=expit(logit(q)+shifts)-q
        env_effect=(1-pn)*env_delta[0]+pn*env_delta[1]
        assert np.isclose(gap*(pn-p),move_effect+select)
        return pn,move_effect,env_effect
    pn,dyn,period=balance(*move)
    extrema=[balance(l,r)[1]+select for l in [mvlo[0],mvhi[0]] for r in [mvlo[1],mvhi[1]]]
    edelta=expit(logit(q)+shifts)-q
    survivor_state=test.loc[test.y.eq(0),"E"]
    measured_p=survivor_state.mean()
    oracle=gap*(measured_p-p)+(1-measured_p)*edelta[0]+measured_p*edelta[1]
    d1=test.y.sum(); n1=test.y.count(); d2=test.ynext.sum(); n2=test.ynext.count()
    N=len(test); c1=N-n1; surv=n1-d1; c2=surv-n2
    assert 0<=c2<=surv and d2<=n2 and n1>0 and n2>0
    return dict(n=N,d1=d1,n1=n1,d2=d2,n2=n2,unknown1=c1,unknown2=c2,
                p=p,after_selection=ps,p_next=pn,risk_healthy=q[0],risk_depleted=q[1],
                loss=move[0],recovery=move[1],dynamics=dyn,selection=select,period=period,
                fixed=dyn+select,adjusted=dyn+select+period,
                environment_only=(1-p)*edelta[0]+p*edelta[1],zero=0.,
                observed_p_next=measured_p,oracle_state=oracle,
                missing_next_test=survivor_state.isna().sum(),
                observed=d2/n2-d1/n1,
                obs_lo=d2/(surv+c1)-(d1+c1)/N,obs_hi=(d2+c2+c1)/(surv+c1)-d1/N,
                fixed_missing_lo=min(extrema),fixed_missing_hi=max(extrema),
                ref_survivors=a.y.eq(0).sum(),ref_missing_state=(a.y.eq(0)&a.E.isna()).sum())


def runs(species,data,variant):
    rows=[]
    for held in sorted(data.cluster.unique()):
        training=data[data.cluster.ne(held)]
        if species=="plant":
            cut=training.loc[training.t.eq(2014),"current"].quantile(.5 if variant=="main" else 1/3)
        else:
            cut=.80 if variant=="main" else .85
        g=data[data.current.notna() & data.age.notna()].copy()
        g["D"]=g.current.le(cut).astype(int)
        g["E"]=g.next.le(cut).astype(float).where(g.next.notna())
        g["ageband"]=np.select([g.age.le(2),g.age.eq(3)],[1,2],default=3)
        ref=g[g.cluster.ne(held)]
        target=g[g.cluster.eq(held)]
        assert set(target.id).isdisjoint(ref.id)
        for (t,e),test in target.groupby(["t","env"]):
            if species=="plant" and t==2016: continue
            a=ref[ref.t.eq(t)&ref.env.eq(e)]
            shift=year_shift(a,ref[ref.t.eq(t+1)]) if species=="plant" else np.zeros(2)
            if test.ynext.count()==0 or test.y.count()==0: continue
            rows.append(dict(species=species,variant=variant,cluster=held,t=t,env=e,cut=cut,
                             **estimate(a,test,shift)))
    return pd.DataFrame(rows)


def summarize(v):
    metrics=["observed","fixed","adjusted","selection","dynamics","period","environment_only",
             "obs_lo","obs_hi","fixed_missing_lo","fixed_missing_hi","oracle_state"]
    # Average plots equally; mice: average cohorts within diet, then five diets equally.
    # The same weights are used for both risk intervals and all competitors.
    rows=[]
    rng=np.random.default_rng(53523)
    for (sp,var,t),g in v.groupby(["species","variant","t"]):
        if g.groupby("cluster").env.nunique().nunique()!=1:
            raise ValueError("Unbalanced diet representation")
        by=g.groupby("cluster")[metrics].mean()
        boot=rng.integers(len(by),size=(10000,len(by)))
        draws=by.observed.to_numpy()[boot].mean(axis=1)
        lo,hi=np.quantile(draws,[.025,.975])
        rows.append(dict(species=sp,variant=var,t=t,folds=len(by),n=int(g.n.sum()),
                         deaths1=int(g.d1.sum()),deaths2=int(g.d2.sum()),ci_lo=lo,ci_hi=hi,
                         positive_gap=int(g.risk_depleted.gt(g.risk_healthy).sum()),cells=len(g),
                         **by.mean().to_dict()))
    return pd.DataFrame(rows)


def compare(folds):
    rows=[]
    for (sp,var),g in folds.groupby(["species","variant"]):
        labels=lambda v: np.where(v>.02,1,np.where(v<-.02,-1,0))
        for model in ["adjusted","fixed","environment_only","zero"]:
            err=(g[model]-g.observed).abs()
            delta=err-g.observed.abs()
            paired=delta.groupby(g.cluster).mean().to_numpy()
            rng=np.random.default_rng(69232)
            samples=paired[rng.integers(len(paired),size=(12000,len(paired)))].mean(axis=1)
            l,h=np.quantile(samples,[.025,.975])
            rows.append(dict(species=sp,variant=var,model=model,cells=len(g),
                             mae=err.mean(),mae_minus_null=delta.mean(),
                             conditional_ci_low=l,conditional_ci_high=h,
                             class_matches=(labels(g[model])==labels(g.observed)).sum()))
    return pd.DataFrame(rows)


if __name__=="__main__":
    if "--from-inputs" in sys.argv:
        sets={species:pd.read_csv(OUT/f"{species}_panel.csv.gz",float_precision="round_trip")
              for species in ["plant","mouse"]}
    else:
        sets={"plant":plants(),"mouse":mice()}
        for species,panel in sets.items():
            panel.to_csv(OUT/f"{species}_panel.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    all_folds=pd.concat([runs(sp,data,v) for sp,data in sets.items() for v in ("main","sensitivity")])
    all_folds.to_csv(OUT/"folds.csv",index=False)
    summary=summarize(all_folds)
    summary.to_csv(OUT/"summary.csv",index=False)
    compare(all_folds).to_csv(OUT/"performance.csv",index=False)
    print(summary[["species","variant","t","n","folds","cells","positive_gap","observed","ci_lo","ci_hi",
                   "fixed","adjusted","dynamics","selection","period","environment_only"]].round(4).to_string(index=False))
