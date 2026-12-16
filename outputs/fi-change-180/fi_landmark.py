"""Validate incremental 180-day death prediction from a two-visit frailty rate."""
from pathlib import Path
import hashlib
import io
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "aging-axes"))
from screen import audit
from rank import standard


def save(name, table):
    pd.DataFrame(table).to_csv(OUT / name, index=False, float_format="%.10g")


def landmarks(include_previous=False, save_flow=True):
    source = pd.read_csv(OUT.parent / "aging-axes/cv_predictions.csv")
    source = source.loc[source.model.eq("context"), ["id", "fold"]]
    assert len(source) == 601 and source.id.is_unique
    src = audit.check.MICE
    sys.path.extend(str(f) for f in src.glob("*.whl"))
    import rdata
    with zipfile.ZipFile(src / "mouse12b.zip") as archive:
        key, = [k for k in archive.namelist() if k.endswith(".RData")]
        content = archive.read(key)
    print("Source RData SHA-256:", hashlib.sha256(content).hexdigest())
    raw = rdata.read_rda(io.BytesIO(content))["merged_dat"].copy()
    items = list(raw.loc[:, "Temp_score":"Piloerection"])
    assert len(items) == 31
    raw["id"] = raw.data_type.astype(str) + "/" + raw["Mouse.ID"].astype(str)
    raw = raw.merge(source, on="id", how="inner", validate="many_to_one")
    assert raw.data_type.astype(str).eq(raw.fold).all()
    raw["visit"] = raw["Time.label"].astype(str)
    raw["sequence"] = pd.to_numeric(raw.visit.str.extract(r"^(?:T|mo)([0-9]+)$", expand=False))
    raw.loc[raw.visit.eq("BL"), "sequence"] = 0
    assert raw.sequence.notna().all() and not raw.duplicated(["id", "sequence"]).any()
    raw = raw.sort_values(["id", "sequence"]).reset_index(drop=True)
    g = raw.groupby("id", sort=False)
    assert not g.age_assess.diff().le(0).any()
    assert g.age_death.nunique().max() == 1
    raw["last"] = g.age_assess.transform("max")
    death = g.age_death.transform("max")
    raw["bad_death"] = death.lt(raw["last"])
    raw["death"] = death.where(~raw.bad_death)
    raw["previous_age"] = g.age_assess.shift()
    raw["previous_visit"] = g.visit.shift()
    raw["gap"] = raw.age_assess - raw.previous_age
    current = raw[items].to_numpy(dtype=float)
    previous = g[items].shift().to_numpy(dtype=float)
    mask = np.isfinite(previous) & np.isfinite(current)
    raw["n_items"] = mask.sum(axis=1)
    denominator = np.maximum(1, raw.n_items)
    raw["fi_previous"] = np.where(mask, previous, 0).sum(axis=1) / denominator
    raw["fi_current"] = np.where(mask, current, 0).sum(axis=1) / denominator
    raw["rate"] = 30 * (raw.fi_current - raw.fi_previous) / raw.gap
    valid = raw.gap.gt(0) & raw.n_items.ge(24)
    for col in ["facility", "diet", "sex", "strain"]:
        raw[col] = raw[col].astype("string").str.strip()
        valid &= raw[col].notna() & ~raw[col].str.lower().isin(["unknown","unreported","na","n/a",""])
    missing_cols = ["missing_" + name for name in items]
    raw[missing_cols] = (~mask).astype(int)
    d = raw[valid].drop_duplicates("id").copy()
    if include_previous:
        d[["prior_" + name for name in items]] = previous[d.index.to_numpy()]
    d["days"] = d.death.fillna(d["last"]) - d.age_assess
    d["event"] = d.death.notna()
    assert d.id.is_unique and d.days.ge(0).all() and d.rate.notna().all()
    assert d.fi_current.between(0, 1).all() and d.fi_previous.between(0, 1).all()
    flow = source.groupby("fold").id.count().rename("first_visit_source").to_frame()
    flow["two_attended"] = raw[raw.previous_age.notna()].groupby("fold").id.nunique()
    flow["landmarks"] = d.groupby("fold").id.count()
    flow["inconsistent_death_dates"] = d.groupby("fold").bad_death.sum()
    if save_flow:
        save("flow_by_cohort.csv", flow.reset_index())
    return d.reset_index(drop=True), missing_cols


def outcomes(d, horizon):
    """G(t-) counts censoring strictly before t; alive at censoring day h is known."""
    status = np.full(len(d),np.nan)
    weight = np.zeros(len(d))
    for _,g in d.groupby("fold"):
        t = g.days.to_numpy()
        died = g.event.to_numpy(dtype=bool)
        grid = np.unique(t[~died & (t < horizon)])
        factors = [1 - np.count_nonzero((t == day) & ~died)/np.count_nonzero(t >= day)
                   for day in grid]
        survival = np.r_[1., np.cumprod(factors)]
        cases = died & (t <= horizon)
        controls = (t > horizon) | (~died & (t == horizon))
        y = np.where(cases,1.,np.where(controls,0.,np.nan))
        observed = cases | controls
        gg = survival[np.searchsorted(grid, np.minimum(t,horizon),side="left")]
        if (survival[-1] <= 0 and not observed.all()) or np.any(gg[observed] <= 0):
            raise ValueError(f"No censoring support in {g.fold.iloc[0]} at {horizon} days")
        status[g.index] = y
        weight[g.index[observed]] = 1/gg[observed]
    return status,weight


def design(d, missing_cols, train, curved):
    age = d.age_assess.to_numpy()/365.25
    continuous = [age, age**2, d.fi_current, np.log(d.gap), d.n_items/31.]
    if curved:
        continuous.append(d.fi_current**2)
    columns = [standard(np.column_stack(continuous),train),d[missing_cols].to_numpy()]
    for c in ["facility","diet","sex","strain"]:
        values = d[c].astype(str).to_numpy()
        columns.append((values[:,None] == np.unique(values[train])).astype(float))
    base = np.column_stack(columns)
    base = base[:,base[train].std(axis=0) > 1e-8]
    rate = standard(d.rate.to_numpy()[:,None],train)
    return base,np.column_stack([base,rate])


def fit(x,y,w,lam):
    keep = np.isfinite(y)
    x=x[keep];y=y[keep];w=w[keep]
    w=w/w.sum()
    def objective(b):
        z=b[0]+x@b[1:]
        err=w*(expit(z)-y)
        value=w.dot(np.logaddexp(0,z)-y*z)+lam*np.sum(b[1:]**2)/2
        return value,np.r_[err.sum(),x.T@err+lam*b[1:]]
    baseline=np.clip(w@y,.001,.999)
    init=np.r_[np.log(baseline/(1-baseline)),np.zeros(x.shape[1])]
    opt=minimize(objective,init,jac=True,method="L-BFGS-B",
                 options={"maxiter":300,"ftol":1.e-13,"gtol":1.e-8})
    if not opt.success:
        raise RuntimeError(opt.message)
    return opt.x


def auc(y,w,p):
    pos=y==1; neg=y==0
    if not pos.any() or not neg.any():
        return np.nan
    dist=p[pos,None]-p[None,neg]
    mass=w[pos,None]*w[None,neg]
    return np.sum(mass*((dist>1e-12)+.5*(np.abs(dist)<=1e-12)))/mass.sum()


def validate(d,missing_cols,h,lam=.1,curved=False,group="fold"):
    d=d.reset_index(drop=True)
    y,w=outcomes(d,h)
    rows=[]; predictions=[]
    for name in sorted(d.fold.unique()):
        test=d.fold.eq(name).to_numpy()
        held_group=d.loc[test,group].unique()
        assert len(held_group)==1
        train=~d[group].isin(held_group).to_numpy()
        assert not set(d.id[train]).intersection(d.id[test])
        xt=design(d,missing_cols,train,curved)
        ys=y[test];ws=w[test]; observed=np.isfinite(ys)
        row=dict(fold=name,withheld=held_group[0],n=int(test.sum()),cases=int(np.sum(ys==1)),controls=int(np.sum(ys==0)),
                 unknown=int((~observed).sum()),estimated_risk=np.dot(ws,np.nan_to_num(ys))/len(ys),
                 largest_ipcw=float(ws.max()))
        ps=[]
        for label,x in zip(["baseline","rate"],xt):
            b=fit(x[train],y[train],w[train],lam)
            p=expit(b[0]+x[test]@b[1:])
            ps.append(p)
            row["brier_"+label]=np.dot(ws[observed],(ys[observed]-p[observed])**2)/len(ys)
            row["auc_"+label]=auc(ys,ws,p)
            row["predicted_"+label]=p.mean()
            if label=="rate":
                row["rate_coefficient_standardized"]=b[-1]
        p0,p1=ps
        row["brier_gain"]=row["brier_baseline"]-row["brier_rate"]
        row["auc_gain"]=row["auc_rate"]-row["auc_baseline"]
        d0=p0*p0-p1*p1
        d1=(1-p0)**2-(1-p1)**2
        observed_gain=np.where(ys==1,d1,d0)
        row["brier_gain_lower"]=np.mean(np.where(observed,observed_gain,np.minimum(d0,d1)))
        row["brier_gain_upper"]=np.mean(np.where(observed,observed_gain,np.maximum(d0,d1)))
        rows.append(row)
        predictions.append(pd.DataFrame(dict(id=d.id[test].to_numpy(),fold=name,known_status=ys,ipcw=ws,
                                             p_baseline=p0,p_rate=p1)))
    return pd.DataFrame(rows),pd.concat(predictions,ignore_index=True)


def overview(folds,tag,h):
    row=dict(analysis=tag,horizon=h,cohorts=len(folds),auc_cohorts=int(folds.auc_gain.notna().sum()),
             mice=folds.n.sum(),deaths=folds.cases.sum(),alive=folds.controls.sum(),unknown=folds.unknown.sum(),
             cohorts_brier_improved=folds.brier_gain.gt(0).sum(),cohorts_auc_improved=folds.auc_gain.gt(0).sum())
    for col in ["brier_baseline","brier_rate","brier_gain","auc_baseline","auc_rate","auc_gain",
                "brier_gain_lower","brier_gain_upper","predicted_baseline","predicted_rate","estimated_risk"]:
        row[col]=folds[col].mean()
    row["animal_weighted_brier_gain"]=np.average(folds.brier_gain,weights=folds.n)
    return row


def jackknife(d,missing_cols,main):
    out=[]
    for drop in d.fold.unique():
        f,_=validate(d[d.fold.ne(drop)],missing_cols,180)
        out.append(dict(omitted=drop,brier_gain=f.brier_gain.mean(),auc_gain=f.auc_gain.mean()))
    jj=pd.DataFrame(out)
    save("refitted_jackknife.csv",jj)
    for col in ["brier_gain","auc_gain"]:
        k=len(jj)
        se=np.sqrt((k-1)/k * ((jj[col]-jj[col].mean())**2).sum())
        radius=student.ppf(.975,k-1)*se
        main[col+"_low95"]=main[col]-radius
        main[col+"_high95"]=main[col]+radius


if __name__=="__main__":
    d,missing_cols=landmarks()
    save("landmarks.csv",d[["id","fold","previous_visit","visit","previous_age","age_assess","gap","n_items",
                            "fi_previous","fi_current","rate","facility","diet","sex","strain","event","days"]])
    results=[];fold_results=[];all_predictions=[]
    for tag,h,lam,curved in [("primary",180,.1,False),("secondary_year",365,.1,False),
                             ("low_penalty",180,.02,False),("high_penalty",180,.5,False),
                             ("curved_fi",180,.1,True),("complete_cohorts",180,.1,False),
                             ("leave_lab_out",180,.1,False)]:
        sample=d
        if tag=="complete_cohorts":
            y,_=outcomes(d,180)
            complete=d.assign(known=np.isfinite(y)).groupby("fold").known.all()
            sample=d[d.fold.isin(complete[complete].index)]
        fold,pred=validate(sample,missing_cols,h,lam,curved,
                           group="facility" if tag=="leave_lab_out" else "fold")
        row=overview(fold,tag,h)
        if tag=="primary":
            jackknife(d,missing_cols,row)
        results.append(row)
        fold_results.append(fold.assign(analysis=tag))
        all_predictions.append(pred.assign(analysis=tag))
    save("summary.csv",results)
    save("held_out_cohorts.csv",pd.concat(fold_results))
    save("predictions.csv",pd.concat(all_predictions))
