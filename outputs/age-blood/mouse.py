"""Factorial predictive gains, calibration, ranking and intermediate-age overlap."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"drido-markers"))
import markers as mk
from analyze import auc, strat_auc

MODELS=("weight","age","rdw","rdw_age","both","both_age","cbc","cbc_age","cbc_temp","cbc_temp_age")
PANEL={"hb":"Hgb","nlr":"NLR","plt":"NumPlt"}


def save(name,f): f.to_csv(OUT/(name+".csv"),index=False,float_format="%.11g")


def factorial(loss, name, age_name):
    a=loss["weight"]-loss["age"]
    m=loss["weight"]-loss[name]
    age_after=loss[name]-loss[age_name]
    markers_after=loss["age"]-loss[age_name]
    shared=a-age_after
    assert np.isclose(shared,m-markers_after)
    return {"age_gain":a,"marker_gain":m,"age_after":age_after,"markers_after":markers_after,
            "shared":shared,"shared_frac_age":shared/a if a>0 else np.nan,
            "retained_frac_marker":markers_after/m if m>0 else np.nan}


def previous():
    v=pd.read_csv(mk.OUT/"comparisons.csv")
    rows=[]
    for (scope,metric),g in v[v.period=="0-180"].groupby(["scope","metric"]):
        rows.append(dict(scope=scope,metric=metric,**factorial(g.set_index("model").value,"both","both_age")))
    save("original_factorial",pd.DataFrame(rows))


def design(d,tr,model):
    use_age=model=="age" or model.endswith("_age")
    X=mk.features(d,tr,"dynamic_age" if use_age else "dynamic")
    group=model.removesuffix("_age")
    if group in ("weight","age"):
        return X
    cols=["rdw"]
    if group in ("cbc","cbc_temp"):
        cols.extend(PANEL)
    if group in ("both","cbc_temp"):
        cols.append("temp")
    diet=d.Diet.to_numpy()
    D=(diet[:,None]==np.unique(diet[tr])).astype(float)
    parts=[X]
    for col in cols:
        x=d[col].to_numpy(dtype=float)
        assert np.isfinite(x).all()
        z=np.zeros_like(x) if x[tr].std()<1e-8 else (x-x[tr].mean())/x[tr].std()
        parts.append(z[:,None])
        if col=="temp":
            parts.append(z[:,None]*(D-D[tr].mean(axis=0)))
    return np.column_stack(parts)


def metrics(d,tag,penalty,output=False,overlap=False):
    pred=mk.predict(d,models=MODELS,design_fn=design,penalty=penalty)
    h=pred[pred.period=="0-180"].copy()
    s=mk.score(h,models=MODELS)
    result={}
    mean=s.groupby("model")[["brier","logloss"]].mean()
    for metric in mean:
        losses=mean[metric]
        for grp in ("rdw","both","cbc","cbc_temp"):
            for key,val in factorial(losses,grp,grp+"_age").items():
                result[metric,grp,key]=val
        for baseline,alternative in [("both","cbc_temp"),("rdw","cbc")]:
            before=losses[baseline]-losses[baseline+"_age"]
            after=losses[alternative]-losses[alternative+"_age"]
            result[metric,alternative,"half_test"]=after-.5*before
            result[metric,alternative,"after_over_before"]=after/before if before>0 else np.nan
            result[metric,alternative,"increment_beyond_"+baseline]=losses[baseline]-losses[alternative]
    age_errors=s.groupby(["landmark","model"]).cal_error.mean().unstack()
    slopes={m:np.polyfit(age_errors.index.to_numpy(dtype=float)/100,age_errors[m],1)[0] for m in MODELS}
    for m in ("rdw","both","cbc","cbc_temp"):
        result["calibration",m,"error_slope_per_100d"]=slopes[m]
        result["calibration",m,"flatter_than_weight"]=slopes["weight"]-slopes[m]
    result["calibration","weight","error_slope_per_100d"]=slopes["weight"]
    rank=[]
    for (gen,age),g in h.groupby(["Generation","landmark"]):
        y=g.y.to_numpy();w=g.ipcw.to_numpy();diet=g.Diet.to_numpy()
        for m in MODELS:
            p=g[m+"_p"].to_numpy()
            rank.append(dict(generation=gen,age=age,model=m,auc=auc(y,w,p),
                             within_diet=strat_auc(y,w,p,diet)))
    ranks=pd.DataFrame(rank)
    for key in ("auc","within_diet"):
        av=ranks.groupby("model")[key].mean()
        for m in ("rdw","both","cbc","cbc_temp"):
            result[key,m,"gain_at_fixed_age"]=av[m+"_age"]-av["age"]
    if overlap:
        tabs,_=mk.gaps(pred,(375,730),["R"],models=MODELS)
        gg=pd.DataFrame(tabs)
        pair=gg[(gg.period=="0-180")&(gg.kind=="direct")].set_index("model")
        result["gap","rdw","direct_change"]=pair.loc["weight","mean"]-pair.loc["rdw","mean"]
        if output: save("intermediate_overlap",gg)
    if output:
        save("loss_"+tag,mean.reset_index())
        save("age_calibration_"+tag,s.groupby(["landmark","model"],as_index=False)[
            ["observed","predicted","cal_error","brier","logloss"]].mean())
        save("ranks_"+tag,ranks)
        save("mouse_predictions_"+tag,h)
    return pd.Series(result,name="estimate").rename_axis(["metric","group","quantity"])


def run(d,tag,penalty=.1,interval=True,overlap=False):
    main=metrics(d,tag,penalty,True,overlap).to_frame()
    if interval:
        reps=pd.concat([metrics(d[d.Generation!=gen],tag,penalty,overlap=overlap)
                        for gen in sorted(d.Generation.unique())],axis=1)
        k=reps.shape[1]
        radius=student.ppf(.975,k-1)*reps.std(axis=1,skipna=False)*(k-1)/np.sqrt(k)
        main["lo"]=main.estimate-radius;main["hi"]=main.estimate+radius
    save("estimates_"+tag,main.reset_index())


def main():
    previous()
    w,info=mk.source_tables()
    wide=mk.source()
    ages=[375,450,600,730,750,900]
    d=mk.annotate(mk.landmarks(w,info,ages=ages),wide)
    for name,trait in PANEL.items():
        v=mk.visits(wide,"CBC",trait).rename(columns={"measured":"rdw_day","value":name})
        d=d.merge(v,on=["MouseID","rdw_day"],how="left",validate="many_to_one")
    required=["temp","rdw",*PANEL]
    included=d[required].notna().all(axis=1)
    fresh=(d.rdw_lag.le(120)&d.temp_lag.le(120))
    flow=d.assign(included=included,fresh=included&fresh).groupby("landmark").agg(
        eligible=("MouseID","size"),with_panel=("included","sum"),fresh=("fresh","sum"),
        median_Rdw_lag=("rdw_lag","median"),median_T_lag=("temp_lag","median")).reset_index()
    save("mouse_coverage",flow)
    main=d[included & d.landmark.isin([450,600,750,900])]
    pair=d[included & fresh & d.landmark.isin([375,730])]
    run(main,"post_cbc")
    run(pair,"fresh_pair",overlap=True)
    run(main,"post_cbc_weak_penalty",penalty=.01,interval=False)


if __name__=="__main__":
    main()
