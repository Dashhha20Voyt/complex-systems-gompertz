"""Reproduce the two landmark comparisons. Run from any directory with numpy/pandas/scipy."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"


def daphnia():
    daily = pd.read_csv(IN / "DaphniaIndividualData.csv", sep=";", decimal=",")
    endpoints = pd.read_csv(IN / "DaphniaEndpoints.csv", sep=";", decimal=",").set_index("uniqueID")
    rows = []
    for animal, series in daily.groupby("uniqueID"):
        series = series.set_index("Age").sort_index()
        assert np.array_equal(series.index, np.arange(len(series)))
        ep = endpoints.loc[animal]
        end = int(ep.MortalityEventTime)
        death = bool(ep.MortalityEventStatus)
        assert end == series.index.max()
        adult = series.index[series.Phase.eq("Ad")]
        if not len(adult):
            continue
        mat = adult.min()
        adult_moults = series.index[(series.Phase == "Ad") & series.Moult.eq(1)]
        for day in range(7, end, 7):
            if day < mat + 14 or (not death and end <= day + 7):
                continue
            now = series.loc[day]
            old = series.loc[day-13:day-7]
            new = series.loc[day-6:day]
            if (series.loc[day-13:day, ["OffspringCounted","Moult"]].isna().any().any()
                    or pd.isna(now.Eggs)):
                continue
            last = adult_moults[adult_moults <= day]
            previous = np.diff(last[-3:])
            temperature = int(now.Temp)
            age = np.log1p(day)
            birth_rate = np.log1p(new.OffspringCounted.sum())
            m = np.log1p(new.Moult.sum())
            record = dict(id=animal, fold=now.Clone, env=str(temperature), time=day,
                          y=int(death and end <= day+7), age=age, age2=age**2,
                          stage=np.log1p(now.AdultStage), eggs=now.Eggs, offspring=birth_rate,
                          elapsed=np.log1p(day-last[-1] if len(last) else day-mat),
                          moult_count=m, dm=m-np.log1p(old.Moult.sum()),
                          db=birth_rate-np.log1p(old.OffspringCounted.sum()),
                          interval=np.nan, di=np.nan)
            for t in (10,15,20,25,30):
                record[f"temp{t}"] = float(temperature == t)
                record[f"age_temp{t}"] = record[f"temp{t}"] * age
            if len(previous) == 2:
                record["interval"] = np.log(previous[-1])
                record["di"] = np.log(previous[-1]/previous[-2])
            rows.append(record)
    return pd.DataFrame(rows)


def plants():
    src = pd.read_csv(IN / "Quarles_Size and Physiology Data.csv", sep="\t", encoding="latin1",
                      na_values=[".",". "])
    rows = []
    for plant, g in src.groupby("Individual"):
        g = g.set_index("Month").sort_index()
        assert g.index.is_unique and g.Block.nunique() == 1
        for month in range(1,13):
            old, now, later = (g.loc[t] for t in (month-1, month, month+1))
            if old.Mortality != "alive" or now.Mortality != "alive" or later.Mortality not in ("alive","dead"):
                continue
            sizes = [now["Total Leaf #"], old["Total Leaf #"], now["# Rosettes"], old["# Rosettes"]]
            if not np.all(np.asarray(sizes) > 0):
                continue
            leaves, previous_leaves, rosettes, previous_rosettes = np.log(sizes)
            rows.append(dict(id=plant, fold=str(now.Block)[0], env=now["Competition Treatment"],
                             time=month, age=float(now.Age.lower()=="old"),
                             competition=float(now["Competition Treatment"]=="Comp"),
                             sin=np.sin(2*np.pi*month/12), cos=np.cos(2*np.pi*month/12),
                             leaves=leaves, rosettes=rosettes, dl=leaves-previous_leaves,
                             dr=rosettes-previous_rosettes, y=int(later.Mortality=="dead")))
    return pd.DataFrame(rows)


def predict(train, test, cols):
    a = train[cols].to_numpy(dtype=float)
    b = test[cols].to_numpy(dtype=float)
    mean, sd = a.mean(axis=0), a.std(axis=0)
    sd[sd < 1e-10] = 1
    a, b = (a-mean)/sd, (b-mean)/sd
    y = train.y.to_numpy()
    def objective(theta):
        linear = theta[0] + a @ theta[1:]
        error = expit(linear) - y
        loss = np.sum(np.logaddexp(0,linear)-y*linear) + 0.5 * (theta[1:] @ theta[1:])
        grad = np.r_[error.sum(), a.T @ error + theta[1:]]
        return loss, grad
    result = minimize(objective, np.zeros(len(cols)+1), jac=True, method="L-BFGS-B",
                      options=dict(ftol=1e-13, maxiter=1500))
    if not result.success:
        raise RuntimeError(result.message)
    return expit(result.x[0] + b @ result.x[1:])


def validate(panel, base, extra, forward=False):
    frames = []
    for fold in sorted(panel.fold.unique()):
        train, test = panel[panel.fold.ne(fold)], panel[panel.fold.eq(fold)]
        if forward == "calendar":
            # Month 0 = May 2016. Training outcomes are known by December 2016.
            train, test = train[train.time <= 6], test[test.time >= 8]
        elif forward:
            train, test = train[train.time <= 6], test[test.time >= 7]
        assert not set(train.id).intersection(test.id)
        assert not test.duplicated(["id","time"]).any()
        out = test[["id","fold","env","time","y"]].copy()
        out["p_base"] = predict(train, test, base)
        out["p_history"] = predict(train, test, base + extra)
        frames.append(out)
    return pd.concat(frames, ignore_index=True)


def results(g):
    squared, log = {}, {}
    for key in ["base","history"]:
        p = g["p_"+key].clip(1e-15,1-1e-15)
        squared[key] = (p-g.y)**2
        log[key] = -np.where(g.y, np.log(p), np.log1p(-p))
    delta = squared["base"]-squared["history"]
    rng = np.random.default_rng(413)
    den, num = np.zeros(3000), np.zeros(3000)
    for _, block in g.assign(delta=delta).groupby("fold"):
        units = block.groupby("id").delta.agg(["sum","size"]).to_numpy()
        chosen = rng.integers(len(units), size=(len(den), len(units)))
        samples = units[chosen].sum(axis=1)
        num += samples[:,0]
        den += samples[:,1]
    lo, hi = np.quantile(num/den, [.025,.975])
    return dict(n=len(g), individuals=g.id.nunique(), deaths=int(g.y.sum()),
                base=squared["base"].mean(), history=squared["history"].mean(),
                gain=delta.mean(), lo=lo, hi=hi, log_gain=(log["base"]-log["history"]).mean())


def main():
    d, p = daphnia(), plants()
    animal_base = ["age","age2","stage","eggs","elapsed","offspring"] + [
        name for t in (10,15,20,25,30) for name in (f"temp{t}",f"age_temp{t}")]
    plant_base = ["age","competition","sin","cos","leaves","rosettes"]
    designs = [
        ("daphnia",d.dropna(subset=["di"]),animal_base+["interval"],["di","db"],False),
        ("daphnia_wide",d,animal_base+["moult_count"],["dm","db"],False),
        ("plant",p,plant_base,["dl","dr"],False),
        ("plant_forward",p,plant_base,["dl","dr"],True),
        ("plant_2017",p,plant_base,["dl","dr"],"calendar")]
    tables, forecasts = [], []
    for name,panel,base,extra,fwd in designs:
        test = validate(panel,base,extra,fwd)
        assert test.groupby("id").y.sum().max() <= 1
        forecasts.append(test.assign(design=name))
        groups = [("all","all",test)]
        for field in ("fold","env"):
            groups += [(field,k,v) for k,v in test.groupby(field)]
        for field,value,frame in groups:
            tables.append(dict(design=name,group=field,value=value,**results(frame)))
    scores=pd.DataFrame(tables)
    scores.to_csv(ROOT/"scores.csv",index=False)
    pd.concat(forecasts).to_csv(ROOT/"predictions.csv",index=False)
    print(scores[scores.group.eq("all")].round(6).to_string(index=False))


if __name__ == "__main__":
    main()
