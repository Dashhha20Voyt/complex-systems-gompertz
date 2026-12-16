"""DRiDO physiological markers, leakage-controlled landmark prediction and overlap."""
from pathlib import Path
import hashlib
import io
import sys
import warnings
import zipfile
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent.parent
DATA=ROOT/"work/drido-markers"
sys.path.insert(0,str(OUT.parent/"weight-aging"))
from analyze import AGES, features, fit, landmarks, source_tables, targets

MODELS=("weight","temp","delta_temp","rdw","both","age","both_age")
BANDS=((0,30),(30,90),(90,180))
BASE=["Generation","Diet","rbin","vbin"]


def save(name, table):
    table.to_csv(OUT/(name+".csv"),index=False,float_format="%.10g")


def source():
    from fi_landmark import audit
    sys.path.extend(str(f) for f in audit.check.MICE.glob("*.whl"))
    import rdata
    DATA.mkdir(parents=True,exist_ok=True)
    path=DATA/"Data_v2.zip"
    if not path.exists():
        with urlopen("https://ndownloader.figshare.com/files/49028137",timeout=120) as f:
            data=f.read()
        assert hashlib.md5(data).hexdigest()=="7cca2c8bf8683601e3e10fcf15ca1ab3"
        path.write_bytes(data)
    assert hashlib.md5(path.read_bytes()).hexdigest()=="7cca2c8bf8683601e3e10fcf15ca1ab3"
    with zipfile.ZipFile(path) as z, warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Missing constructor for R class.*")
        wide=rdata.read_rds(io.BytesIO(z.read("Data/AllData_20240509.RDS")))
    assert wide.MouseID.is_unique
    return wide


def visits(wide, domain, trait):
    rows=[]
    for col in wide:
        if not col.endswith("_"+domain+"_"+trait):
            continue
        date=col.removesuffix(trait)+"AgeInDays"
        v=wide[["MouseID",date,col]].dropna().copy()
        v.columns=["MouseID","measured","value"]
        rows.append(v)
    out=pd.concat(rows).sort_values(["MouseID","measured"])
    assert not out.duplicated(["MouseID","measured"]).any()
    return out


def annotate(d,wide):
    temp=visits(wide,"Frailty","Temperature")
    rdw=visits(wide,"CBC","RDWcv")
    pre=temp[temp.measured<180].drop_duplicates("MouseID",keep="last").set_index("MouseID")
    rows=[]
    for a,g in d.groupby("landmark"):
        for marker,v in [("temp",temp),("rdw",rdw)]:
            prior=v[v.measured<=a].drop_duplicates("MouseID",keep="last").set_index("MouseID")
            g=g.join(prior.rename(columns={"value":marker,"measured":marker+"_day"}),on="MouseID")
            g[marker+"_lag"]=a-g[marker+"_day"]
        g["delta_temp"]=(g.temp-g.MouseID.map(pre.value)).where(g.temp_day>g.MouseID.map(pre.measured))
        rows.append(g)
    out=pd.concat(rows,ignore_index=True)
    assert out[["temp_lag","rdw_lag"]].stack().dropna().ge(0).all()
    return out


def design(d,tr,model):
    X=features(d,tr,"dynamic_age" if model in ("age","both_age") else "dynamic")
    diet=d.Diet.to_numpy()
    D=(diet[:,None]==np.unique(diet[tr])).astype(float)
    parts=[X]
    included={"both":["temp","rdw"],"both_age":["temp","rdw"],"temp":["temp"],
              "delta_temp":["delta_temp"],"rdw":["rdw"]}.get(model,[])
    for col in included:
        val=d[col].to_numpy(dtype=float)
        used=val[tr & np.isfinite(val)]
        if not len(used) or used.std()<1e-8:
            continue
        z=np.where(np.isfinite(val),(val-used.mean())/used.std(),0.)[:,None]
        parts.append(z)
        if col in ("temp","delta_temp"):
            parts.append(z*(D-D[tr].mean(axis=0)))
    return np.column_stack(parts)


def window_truth(d,a,b):
    y,w=targets(d,b)
    if a:
        y=np.where((y==1)&(d.days<=a),0.,y)
    return y,w


def conditional_truth(d,a,b):
    risk=d.days.gt(a).to_numpy()
    subset=d[risk].copy().reset_index(drop=True)
    subset["days"]-=a
    y,w=targets(subset,b-a)
    return risk,y,w


def predict(d,models=MODELS,design_fn=design,penalty=.1):
    d=d.reset_index(drop=True)
    stages=[conditional_truth(d,a,b) for a,b in BANDS]
    output=[]
    for fold in sorted(d.Generation.unique()):
        tr=d.Generation.ne(fold).to_numpy()
        assert not set(d.MouseID[tr]).intersection(d.MouseID[~tr])
        parts={key:d.loc[~tr,["MouseID","Generation","Diet","landmark","days","event",
                               "ratio","rate","temp","rdw"]].copy() for key in (*BANDS,(0,180))}
        for model in models:
            survival=np.ones(len(d))
            for (a,b),(risk,y,w) in zip(BANDS,stages):
                X=design_fn(d,tr & risk,model)
                train=tr[risk]
                coef=fit(X[risk][train],y[train],w[train],penalty)
                chance=expit(coef[0]+X@coef[1:])
                parts[a,b][model+"_p"]=(survival*chance)[~tr]
                survival*=1-chance
            parts[0,180][model+"_p"]=1-survival[~tr]
            if model=="weight":
                cuts=np.quantile(1-survival[tr],[.25,.5,.75])
                quart=np.searchsorted(cuts,1-survival[~tr])+1
                for part in parts.values():
                    part["quartile"]=quart
        for (a,b),part in parts.items():
            y,w=window_truth(d,a,b)
            part["y"],part["ipcw"]=y[~tr],w[~tr]
            part["period"]=f"{a}-{b}"
            output.append(part)
    return pd.concat(output,ignore_index=True)


def score(pred,models=MODELS):
    rows=[]
    for (gen,age,period),g in pred.groupby(["Generation","landmark","period"]):
        y,w=g.y.to_numpy(),g.ipcw.to_numpy()
        ok=np.isfinite(y)
        for m in models:
            p=np.clip(g[m+"_p"].to_numpy(),1e-12,1-1e-12)
            yy,pp,ww=y[ok],p[ok],w[ok]
            rows.append(dict(Generation=gen,landmark=age,period=period,model=m,n=len(g),
                             brier=ww@((yy-pp)**2)/len(g),
                             logloss=-ww@(yy*np.log(pp)+(1-yy)*np.log1p(-pp))/len(g),
                             observed=ww@yy/len(g),predicted=p.mean()))
    s=pd.DataFrame(rows)
    s["cal_error"]=s.observed-s.predicted
    return s


def benchmark(scores):
    rows=[]
    for period,s in scores.groupby("period"):
        mean=s.groupby("model")[["brier","logloss"]].mean()
        for metric in mean:
            denom=mean.loc["weight",metric]-mean.loc["age",metric]
            for m in MODELS:
                gain=mean.loc["weight",metric]-mean.loc[m,metric]
                rows.append(dict(period=period,model=m,metric=metric,gain=gain,
                                 value=mean.loc[m,metric],fraction=gain/denom if denom>0 else np.nan))
    return pd.DataFrame(rows)


def refit_ci(d,main):
    reps=[]
    for dropped in sorted(d.Generation.unique()):
        reps.append(benchmark(score(predict(d[d.Generation!=dropped]))).assign(omit=dropped))
    reps=pd.concat(reps,ignore_index=True)
    keys=["period","model","metric"]
    spread=reps.groupby(keys).gain.std().rename("sd").reset_index()
    main=main.merge(spread,on=keys,validate="one_to_one")
    k=d.Generation.nunique()
    radius=student.ppf(.975,k-1)*main.sd*(k-1)/np.sqrt(k)
    return main.assign(lo=main.gain-radius,hi=main.gain+radius).drop(columns="sd")


def gaps(pred,ages,markers,models=MODELS):
    """Direct covariate standardisation and calibration error on an identical target."""
    g=pred[pred.landmark.isin(ages)].copy()
    g["rbin"]=np.minimum(19,np.floor(g.ratio*20)).astype(int)
    g["vbin"]=np.floor(g.rate).astype(int)
    g["T"]=np.floor(g.temp)
    g["R"]=np.floor(np.exp(g.rdw))
    fine=BASE+markers
    # Use one support definition and the 180d censoring weights for additive bands.
    h=g[g.period=="0-180"].copy()
    h=h.dropna(subset=fine)
    n=h.groupby(fine+["landmark"]).agg(n=("MouseID","size"),mass=("ipcw","sum")).unstack()
    if not set(ages).issubset(n.n.columns):
        return [],[]
    n=n.dropna()
    n=n[(n.mass>0).all(axis=1)]
    if n.empty:
        return [],[]
    target=n.n.min(axis=1).rename("target").reset_index()
    h=h.merge(target,on=fine,validate="many_to_one")
    sel=h[["MouseID","landmark","ipcw","y"]].rename(columns={"ipcw":"w180","y":"y180"})
    # Common predicted risk quartile label for each coarse cell (median mouse rank).
    quart=h.groupby(BASE).quartile.median().apply(np.ceil).astype(int).rename("q")
    g=g.merge(sel,on=["MouseID","landmark"],validate="many_to_one").join(quart,on=BASE)
    coverage=dict(pair=f"{ages[0]}-{ages[1]}",fine="+".join(markers) or "weight_only",cells=len(n),
                  coarse_cells=target.groupby(BASE).ngroups,
                  coarse_with_multiple_marker_bins=int((target.groupby(BASE).size()>1).sum()),
                  young=(h.landmark==ages[0]).sum(),old=(h.landmark==ages[1]).sum(),
                  target_mass=target.target.sum())
    rows=[]; details=[]
    for period,v in g.groupby("period"):
        a,b=map(int,period.split("-"))
        v=v.copy()
        v["weighted_event"]=v.w180*((v.y180==1)&v.days.gt(a)&v.days.le(b))
        # All rows appear once per starting age and period. For direct gaps the
        # matching distribution is the model-specific marginal of the same target.
        sets=[("weight",[])]
        if "T" in markers:
            sets.append(("temp",["T"]))
        if "R" in markers:
            sets.append(("rdw",["R"]))
        if len(markers)==2:
            sets.append(("both",markers))
        for m,more in sets:
            keys=BASE+more
            masses=target.groupby(keys).target.sum()
            sides=v.groupby(keys+["landmark"]).agg(num=("weighted_event","sum"),den=("w180","sum")).unstack()
            delta=sides.num[ages[1]]/sides.den[ages[1]]-sides.num[ages[0]]/sides.den[ages[0]]
            vals=pd.concat([delta.rename("delta"),masses],axis=1).reset_index().join(quart,on=BASE)
            append_gap(rows,details,vals,coverage,period,m,"direct")
        for m in models:
            # Here weights and included mice are EXACTLY the same across models.
            v["p"]=v[m+"_p"]
            sides=v.groupby(fine+["landmark"]).agg(num=("weighted_event","sum"),
                                                   den=("w180","sum"),p=("p","mean")).unstack()
            errors=sides.num/sides.den-sides.p
            delta=errors[ages[1]]-errors[ages[0]]
            vals=target.join(delta.rename("delta"),on=fine).join(quart,on=BASE)
            append_gap(rows,details,vals,coverage,period,m,"calibration_residual")
    return rows,details


def append_gap(rows,details,vals,coverage,period,model,kind):
    assert vals.delta.notna().all()
    meta=dict(**coverage,period=period,model=model,kind=kind)
    summary=dict(meta,mean=np.average(vals.delta,weights=vals.target))
    for grouping,cols in [("generation_diet",["Generation","Diet"]),("quartile",["q"])]:
        tmp=vals.assign(signed=vals.target*vals.delta).groupby(cols)[["signed","target"]].sum()
        tmp["gap"]=tmp.signed/tmp.target
        summary["abs_"+grouping]=np.average(abs(tmp.gap),weights=tmp.target)
        for ix,row in tmp.iterrows():
            details.append(dict(**meta,grouping=grouping,group=str(ix),mass=row.target,gap=row.gap))
    rows.append(summary)


def main():
    weights,info=source_tables()
    d=annotate(landmarks(weights,info,ages=(*AGES,375,1080)),source())
    original=d[d.landmark.isin(AGES)].copy()
    assert len(original)==3511 and original.MouseID.nunique()==910
    known=d.temp.notna()&d.rdw.notna()
    recent=known&d.temp_lag.le(120)&d.rdw_lag.le(120)
    rows=[]
    for a,g in d.groupby("landmark"):
        rows.append(dict(age=a,eligible=len(g),temp=g.temp.count(),delta_temp=g.delta_temp.count(),
            rdw=g.rdw.count(),both=known[g.index].sum(),recent=recent[g.index].sum(),
            temp_lag=g.temp_lag.median(),rdw_lag=g.rdw_lag.median()))
    save("coverage",pd.DataFrame(rows))
    scores=[]; comparisons=[]; gr=[]; gd=[]
    scopes={"all":original,"complete":original[known.loc[original.index]],
            "recent_pair":d[d.landmark.isin([375,1080])&recent]}
    for tag,sample in scopes.items():
        pred=predict(sample)
        sc=score(pred)
        scores.append(sc.assign(scope=tag))
        comparisons.append(refit_ci(sample,benchmark(sc)).assign(scope=tag))
        if tag=="all":
            pair,subsets=(300,900),[[],["T"]]
        elif tag=="complete":
            pair,subsets=(450,900),[["R"],["T","R"]]
        else:
            pair,subsets=(375,1080),[["R"],["T","R"]]
        for markers in subsets:
            tab,detail=gaps(pred,pair,markers)
            gr.extend(tab);gd.extend(detail)
        save("predictions_"+tag,pred)
    allscores=pd.concat(scores,ignore_index=True)
    save("scores_by_generation",allscores)
    save("scores_by_age",allscores.groupby(["scope","landmark","period","model"],as_index=False)[
         ["brier","logloss","observed","predicted","cal_error"]].mean())
    save("comparisons",pd.concat(comparisons,ignore_index=True))
    save("age_gaps",pd.DataFrame(gr));save("gap_strata",pd.DataFrame(gd))


if __name__=="__main__":
    main()
