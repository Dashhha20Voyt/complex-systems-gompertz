"""Decompose the previously reported overlap contrast on the same baseline population."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import beta, t as student

from analyze import OUT, auc, features, fit, landmarks, save, source_tables, targets
from external import external_tables

KEY = ["Generation","Diet","r_bin","v_bin"]
PERIODS = [(0,30),(30,90),(90,180)]


def add_rolling(d,weights):
    rows=[]
    for age,v in d.groupby("landmark"):
        window=weights[weights.age.between(age-120,age)]
        peak=window.groupby("MouseID").weight.agg(rolling_peak="max",rolling_count="count")
        part=v.join(peak,on="MouseID")
        part=part[part.rolling_count.ge(3)].copy()
        part["rolling"]=part.current/part.rolling_peak
        rows.append(part)
    return pd.concat(rows,ignore_index=True)


def external_rolling(weights,info):
    development=add_rolling(landmarks(weights,info),weights)
    assert len(development)==3511
    tests=[]
    for strain in ["AKRJ_F","C57_F"]:
        w,i=external_tables(strain)
        d=landmarks(w,i)
        d=add_rolling(d,w)
        tests.append(d[d.entry<=d.landmark-120])
    ext=pd.concat(tests,ignore_index=True)
    rows=[]
    for h in (30,60,180):
        merged=pd.concat([development,ext],ignore_index=True)
        merged["ratio"]=merged["rolling"]
        train=np.arange(len(merged))<len(development)
        X=features(merged,train,"dynamic")
        y,w=targets(development,h)
        b=fit(X[train],y,w,.1)
        scored=ext.assign(pred=expit(b[0]+X[~train]@b[1:]))
        for (strain,age),g in scored.groupby(["Generation","landmark"]):
            yy=(g.days<=h).astype(int).to_numpy()
            p=g.pred.to_numpy()
            n=len(g); k=int(yy.sum())
            rows.append(dict(strain=strain,landmark=age,horizon=h,n=n,events=k,observed=k/n,
                             lo=beta.ppf(.025,k,n-k+1) if k else 0,
                             hi=beta.ppf(.975,k+1,n-k) if k<n else 1,
                             predicted=p.mean(),auc=auc(yy,np.ones(n),p),
                             brier=np.mean((yy-p)**2),median_weights_120d=g.rolling_count.median()))
    return pd.DataFrame(rows)


def baseline(d, ratio):
    g=d.copy()
    g["r_bin"]=np.minimum(19,np.floor(g[ratio]*20)).astype(int)
    g["v_bin"]=np.floor(g.rate).astype(int)
    status,w=targets(g.reset_index(drop=True),180)
    g["outcome"]=status
    g["ipcw"]=w
    tab=g.groupby(KEY+["landmark"]).agg(n=("MouseID","size"),mass=("ipcw","sum")).unstack()
    tab=tab.dropna()
    tab=tab[(tab.mass>0).all(axis=1)]
    common=tab.n.min(axis=1).rename("overlap_n")
    g=g.join(common,on=KEY,how="inner",validate="many_to_one")
    group=g.groupby(KEY+["landmark"])
    g["baseline_w"]=g.overlap_n/group.MouseID.transform("size")
    # Keep one denominator for all event-time bands: the exact previous 180-day
    # IPCW estimator decomposes additively, including in censored cells.
    g["event_w"]=g.overlap_n*g.ipcw/group.ipcw.transform("sum")
    return g


def decompose(g):
    rows=[]
    for (a,b) in PERIODS:
        row=dict(start=a,end=b)
        for age,v in g.groupby("landmark"):
            total=v.baseline_w.sum()
            deaths=v.outcome.eq(1)
            earlier=v.loc[deaths & v.days.le(a),"event_w"].sum()/total
            mask=deaths & v.days.gt(a) & v.days.le(b)
            inc=v.loc[mask,"event_w"].sum()/total
            conditional=inc/(1-earlier)
            row.update({f"n{age}":len(v),f"events{age}":mask.sum(),f"inc{age}":inc,
                        f"cond{age}":conditional,
                        f"mean_hazard{age}":-np.log1p(-conditional)/(b-a)})
        row["gap"]=row["inc900"]-row["inc300"]
        rows.append(row)
    return pd.DataFrame(rows)


def summarize(v, field):
    return np.average(v[field],weights=v.baseline_w) if len(v) else np.nan


def changes(g,weights):
    rows=[]
    for age,v in g.groupby("landmark"):
        for t in (30,90,180):
            eligible=v[v.days.gt(t)]  # alive and under observation at target date
            near=weights[weights.age.between(age+t-8,age+t)].sort_values("age")
            near=near.drop_duplicates("MouseID",keep="last")[["MouseID","weight"]]
            measured=eligible.merge(near.rename(columns={"weight":"later"}),on="MouseID",validate="one_to_one")
            measured["change_pct"]=100*(measured.later/measured.current-1)
            rows.append(dict(age=age,day=t,baseline=len(v),alive_observed=len(eligible),
                             measured=len(measured),mean_change_pct=summarize(measured,"change_pct")))
    return pd.DataFrame(rows)


def loss_before_death(g, weights):
    """Descriptive counts among known deaths; exclude weights on the exit date."""
    rows=[]
    for age,v in g.groupby("landmark"):
        cases=v[v.outcome.eq(1)]
        after=weights[weights.age.between(age+1,age+179)].merge(
            cases[["MouseID","current","days"]],on="MouseID",validate="many_to_one")
        after=after[after.age<age+after.days].copy()
        after["drop"]=after.weight<=.9*after.current
        last=after.groupby("MouseID").age.max()
        exit_age=age+cases.set_index("MouseID").days
        lag=exit_age.reindex(last.index)-last
        rows.append(dict(age=age,known_deaths=len(cases),had_post_weight=after.MouseID.nunique(),
                         documented_drop=after.loc[after["drop"],"MouseID"].nunique(),
                         median_days_last_weight_to_exit=lag.median(),
                         last_weighing_within_8_days=lag.le(8).sum()))
    return pd.DataFrame(rows)


def intervals(g):
    main=decompose(g)
    reps=[]
    for code in sorted(g.Generation.unique()):
        v=decompose(g[g.Generation!=code])
        reps.append(v.assign(omitted=code))
    low=pd.concat(reps,ignore_index=True)
    k=g.Generation.nunique()
    def radius(values):
        return student.ppf(.975,k-1)*values.std(ddof=1)*(k-1)/np.sqrt(k)
    main["radius"]=main.end.map(low.groupby("end").gap.agg(radius))
    full=main.gap.sum()
    rad=radius(low.groupby("omitted").gap.sum())
    return main,dict(risk300=main.inc300.sum(),risk900=main.inc900.sum(),gap=full,
                    lo=full-rad,hi=full+rad,cells=g.groupby(KEY).ngroups,
                    n300=g.landmark.eq(300).sum(),n900=g.landmark.eq(900).sum())


def akr_auc():
    p=pd.read_csv(OUT/"external_predictions.csv")
    v=p[(p.horizon==60)&p.Generation.eq("AKRJ_F")].copy()
    y=v.observed.to_numpy()
    rows=[]
    rng=np.random.default_rng(14012026)
    for name,pred in [("lower fraction of peak",1.-v.ratio),("frozen ratio model",v.p_ratio),
                      ("frozen ratio + rate",v.p_dynamic)]:
        pos=pred[y==1].to_numpy(); neg=pred[y==0].to_numpy()
        diff=pos[:,None]-neg[None,:]
        pairs=(diff>1e-12)+.5*(np.abs(diff)<=1e-12)
        estimates=[]
        for _ in range(20):
            i=rng.integers(len(pos),size=(1000,len(pos)))
            j=rng.integers(len(neg),size=(1000,len(neg)))
            estimates.extend(pairs[i[:,:,None],j[:,None,:]].mean(axis=(1,2)))
        lo,hi=np.quantile(estimates,[.025,.975])
        score=auc(y,np.ones(len(y)),pred.to_numpy())
        assert abs(score-pairs.mean())<1.e-10
        rows.append(dict(score=name,cases=len(pos),controls=len(neg),auc=score,lo=lo,hi=hi))
    return pd.DataFrame(rows)


if __name__=="__main__":
    weights,info=source_tables()
    d=landmarks(weights,info,ages=(300,900))
    orig_n=len(d)
    d=add_rolling(d,weights)
    assert len(d)==orig_n
    assert np.allclose(d.loc[d.landmark==300,"rolling"],
                       d.loc[d.landmark==300,"ratio"])
    inc=[]; overall=[]
    for field in ("ratio","rolling"):
        groups=baseline(d,field)
        series,full=intervals(groups)
        inc.append(series.assign(peak=field))
        overall.append(dict(peak=field,**full))
        if field=="ratio":
            old=pd.read_csv(OUT/"pooled_180_overlap.csv").iloc[0]
            assert full["n300"]==old.n300 and full["n900"]==old.n900
            np.testing.assert_allclose(full["gap"],old.difference,atol=1.e-9)
            save("followup_weight_change",changes(groups,weights))
            save("followup_prior_to_death",loss_before_death(groups,weights))
    save("followup_intervals",pd.concat(inc,ignore_index=True))
    save("followup_peaks",pd.DataFrame(overall))
    save("followup_akr_auc",akr_auc())
    save("followup_external120",external_rolling(weights,info))
