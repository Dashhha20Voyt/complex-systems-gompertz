"""Out-of-generation multi-age landmark prediction from longitudinal body weight."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "fi-stop-test"))
from drido_weight import source_tables, strat_auc
from test_index import auc, fit, outcomes, standard

AGES = (300, 450, 600, 750, 900)
MODELS = ("controls","age","absolute","absolute_diet","ratio","dynamic","dynamic_age",
          "early","early_dynamic")
PAIRS = (("controls","age"),("absolute","absolute_diet"),("absolute_diet","ratio"),
         ("ratio","dynamic"),("dynamic","dynamic_age"),("early","early_dynamic"))


def save(name, table):
    table.to_csv(OUT/(name+".csv"), index=False, float_format="%.10g")


def landmarks(weights, info, ages=AGES):
    weights = weights.sort_values(["MouseID","age"])
    w = weights[weights.age >= 180].copy()
    w["peak"] = w.groupby("MouseID").weight.cummax()
    w["history_n"] = w.groupby("MouseID").cumcount()+1
    w["history_starts"] = w.groupby("MouseID").age.transform("min")
    ref = weights[weights.age.between(120,179)].groupby("MouseID").weight.agg(["median","count"])
    ref = ref["median"].where(ref["count"]>=3).rename("early_ref")
    rows = []
    for age in ages:
        recent = w[w.age.between(age-14,age)].drop_duplicates("MouseID",keep="last")
        previous = weights[weights.age.between(age-51,age-23)].merge(
            recent.rename(columns={"age":"current_age","weight":"current"}), on="MouseID")
        previous["gap"] = previous.current_age-previous.age
        previous["distance"] = (previous.gap-30).abs()
        pairs = previous[previous.distance.le(7)].sort_values(["distance","age"]).drop_duplicates("MouseID")
        d = info[info.SurvDays>age].merge(pairs[pairs.history_n.ge(3)], on="MouseID",validate="one_to_one")
        d = d.join(ref,on="MouseID")
        d["early_ratio"] = d.current/d.early_ref
        d["ratio"] = d.current/d.peak
        d["rate"] = 30*(d.current-d.weight)/d.gap
        d["lag"] = age-d.current_age
        d["log_gap"] = np.log(d.gap)
        d["days"] = d.SurvDays-age
        d["event"] = d.Died & d.COE.ne("Missing (MSG)")
        d["landmark"] = age
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def features(d, train, model):
    age = d.landmark.to_numpy()
    diet = d.Diet.to_numpy()
    # Unseen categories cannot silently become the reference environment.
    levels = np.unique(diet[train])
    assert set(diet).issubset(levels)
    diets = (diet[:,None] == levels).astype(float)
    pieces = [standard(d[["lag","log_gap"]].to_numpy(),train), diets]
    age_used = model in ("age","dynamic_age")
    if age_used:
        pieces.append((age[:,None]==np.unique(age[train])).astype(float))
    if model not in ("controls","age"):
        column = "current" if model.startswith("absolute") else (
            "early_ratio" if model.startswith("early") else "ratio")
        x = d[column].to_numpy()
        z = standard(np.column_stack([x,x**2]),train)
        pieces.append(z)
        if model != "absolute":
            # Center indicators to separate shared slope from diet deviations.
            pieces.append(z[:,[0]] * (diets-diets[train].mean(axis=0)))
        if model in ("dynamic","dynamic_age","early_dynamic"):
            pieces.append(standard(d[["rate"]].to_numpy(),train))
    X = np.column_stack(pieces)
    return X[:,X[train].std(axis=0)>1.e-8]


def targets(d,h):
    strata = d.Generation.astype(str)+"/"+d.landmark.astype(str)
    return outcomes(d.assign(fold=strata),h)


def km(g, h):
    t, e = g.days.to_numpy(), g.event.to_numpy(dtype=bool)
    at, deaths = np.unique(t[e & (t<=h)],return_counts=True)
    risk_sets = len(t)-np.searchsorted(np.sort(t),at)
    return 1.-np.prod(1.-deaths/risk_sets)


def records(d, h, omitted=None, lam=.1, predictions=False):
    """Keep animals and all their landmark records together throughout validation."""
    d = d if omitted is None else d[d.Generation.ne(omitted)]
    d = d.reset_index(drop=True)
    y,w = targets(d,h)
    allscores, allpred = [], []
    for generation in sorted(d.Generation.unique()):
        test = d.Generation.eq(generation).to_numpy()
        train = ~test
        assert not set(d.MouseID[test]).intersection(d.MouseID[train])
        held = d.loc[test,["MouseID","Generation","Diet","landmark","days","event","ratio","rate"]].rename(
            columns={"ratio":"state_ratio"})
        assert not set(MODELS).intersection(held.columns)
        yy, ww = y[test],w[test]
        held["outcome"],held["ipcw"] = yy,ww
        held = held.reset_index(drop=True)
        for model in MODELS:
            X = features(d,train,model)
            b = fit(X[train],y[train],w[train],lam)
            held[model] = expit(b[0]+X[test]@b[1:])
        if predictions:
            allpred.append(held.assign(horizon=h))
        for age,g in held.groupby("landmark"):
            yy,ww = g.outcome.to_numpy(),g.ipcw.to_numpy()
            known = np.isfinite(yy)
            for model in MODELS:
                p = g[model].to_numpy()
                allscores.append(dict(generation=generation,landmark=age,model=model,horizon=h,
                    brier=ww[known]@((yy[known]-p[known])**2)/len(p),
                    auc=auc(yy,ww,p),within=strat_auc(yy,ww,p,g.Diet.to_numpy())))
    return pd.DataFrame(allscores),allpred


def contrasts(table):
    means = table.groupby("model")[["brier","auc","within"]].mean()
    rows = []
    for base,new in PAIRS:
        delta = (means.loc[new]-means.loc[base])*[-1,1,1]
        rows += [dict(comparison=base+"->"+new, metric=k, value=v) for k,v in delta.items()]
    age_gain = means.loc["controls","brier"]-means.loc["age","brier"]
    if table.landmark.nunique()>1 and age_gain>0:
        remaining = means.loc["dynamic","brier"]-means.loc["dynamic_age","brier"]
        rows.append(dict(comparison="fraction_age_brier_accounted",metric="fraction",value=1-remaining/age_gain))
    return pd.DataFrame(rows)


def curves(pred,h):
    cells = []
    for (gen,age,diet),g in pred.groupby(["Generation","landmark","Diet"]):
        cells.append(dict(generation=gen,landmark=age,diet=diet,n=len(g),observed=km(g,h),
                          **{m:g[m].mean() for m in MODELS}))
    cells = pd.DataFrame(cells)
    assert len(cells)==pred.Generation.nunique()*pred.landmark.nunique()*5
    profile = cells.groupby("landmark")[["observed",*MODELS]].mean().reset_index()
    mix = []
    for (gen,age),g in pred.groupby(["Generation","landmark"]):
        mix.append(dict(generation=gen,landmark=age,observed=km(g,h),
                        **{m:g[m].mean() for m in MODELS}))
    natural = pd.DataFrame(mix).groupby("landmark")[["observed",*MODELS]].mean().reset_index()
    return profile,natural,cells


def overlap(pred):
    g = pred[pred.landmark.isin([300,900])].copy()
    g["r_bin"] = np.minimum(19,np.floor(g.state_ratio*20)).astype(int)
    g["v_bin"] = np.floor(g.rate).astype(int)
    g["events_w"] = (g.ipcw*g.outcome.fillna(0))
    keys = ["Generation","Diet","r_bin","v_bin"]
    cells = g.groupby(keys+["landmark"]).agg(n=("MouseID","size"),mass=("ipcw","sum"),
            deaths=("events_w","sum"),ratio=("state_ratio","mean"),rate=("rate","mean")).unstack()
    cells = cells.dropna()
    cells = cells[(cells.mass>0).all(axis=1)]
    masses = cells.n.min(axis=1)
    result = {"cells":len(cells),"overlap_mass":masses.sum()}
    for age in (300,900):
        result[f"n{age}"] = cells.n[age].sum()
        result[f"risk{age}"] = np.average(cells.deaths[age]/cells.mass[age],weights=masses)
        for var in ["ratio","rate"]:
            result[f"{var}{age}"] = np.average(cells[var][age],weights=masses)
    result["difference"] = result["risk900"]-result["risk300"]
    return result


def run(d,h,scope,lam=.1,full_jack=True):
    results = []
    folds = [None,*sorted(d.Generation.unique())] if full_jack else [None]
    for omitted in folds:
        sc, pp = records(d,h,omitted,lam,predictions=True)
        pred = pd.concat(pp,ignore_index=True)
        est = contrasts(sc)
        if d.landmark.nunique()>1:
            curve,natural,cells = curves(pred,h)
            c = curve.set_index("landmark")
            jump = c.loc[900]-c.loc[300]
            extra = [dict(comparison="900_minus_300",metric=k,value=v) for k,v in jump.items()]
            extra.append(dict(comparison="900_minus_300",metric="observed_minus_dynamic",
                              value=jump.observed-jump.dynamic))
            ov = overlap(pred)
            extra.append(dict(comparison="overlap",metric="risk_difference",value=ov["difference"]))
            est = pd.concat([est,pd.DataFrame(extra)],ignore_index=True)
            if omitted is None:
                save(f"{scope}_{h}_profile",curve)
                save(f"{scope}_{h}_natural_mix",natural)
                save(f"{scope}_{h}_diet_cells",cells)
                save(f"{scope}_{h}_overlap",pd.DataFrame([ov]))
        if omitted is None:
            save(f"{scope}_{h}_scores",sc)
            save(f"{scope}_{h}_predictions",pred)
        results.append(est.assign(omitted="none" if omitted is None else omitted))
    all_results = pd.concat(results,ignore_index=True)
    main = all_results[all_results.omitted=="none"].drop(columns="omitted")
    if full_jack:
        aux=all_results[all_results.omitted!="none"].groupby(["comparison","metric"]).value.agg(["std","count"])
        main=main.merge(aux,on=["comparison","metric"])
        assert (main["count"]==6).all()
        radius=student.ppf(.975,5)*main["std"]*5/np.sqrt(6)
        main["lo"],main["hi"]=main.value-radius,main.value+radius
        main=main.drop(columns=["std","count"])
    save(f"{scope}_{h}_contrasts",main)


if __name__=="__main__":
    weights,info = source_tables()
    d=landmarks(weights,info)
    assert d.early_ref.notna().all() and not d.duplicated(["MouseID","landmark"]).any()
    assert d.ratio.between(0,1).all() and d.history_starts.le(210).all()
    rows=[]
    for age,g in d.groupby("landmark"):
        for h in (30,60,180):
            y,_=targets(g.reset_index(drop=True),h)
            rows.append(dict(landmark=age,horizon=h,at_risk=(info.SurvDays>age).sum(),assessed=len(g),
                             events=(y==1).sum(),censored=np.isnan(y).sum(),
                             min_n_peak=g.history_n.min(),median_n_peak=g.history_n.median()))
    save("coverage",pd.DataFrame(rows))
    for h in (180,60,30):
        run(d,h,"pooled")
        run(d[d.landmark==600],h,"day600")
    run(d,180,"weaker_penalty",lam=.01,full_jack=False)
