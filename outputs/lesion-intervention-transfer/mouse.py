"""Out-of-cohort, out-of-diet supervised projection of the 22 DRiDO items."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
SOURCE = OUT.parent/"drido-item-network"
OMIT = {"AgeInDays", "BWTest", "Frailty", "FrailtyAdj", "Temperature", "TDA"}


def load():
    d = pd.read_csv(SOURCE/"items.csv.gz").merge(pd.read_csv(SOURCE/"endpoint.csv"),
            on=["MouseID","Diet","Cohort"], validate="one_to_one")
    keys = sorted(c.split("_Frailty_")[1] for c in d if c.startswith("Y1B_Frailty_")
                  and c.split("_Frailty_")[1] not in OMIT)
    assert len(keys) == 22
    visits = []
    for wave in ("Y1B", "Y2A", "Y2B", "Y3A", "Y3B"):
        part = d[["MouseID","Diet","Cohort","Generation","SurvDays","Died"]].copy()
        part["age"] = d[f"{wave}_Frailty_AgeInDays"]
        part[keys] = d[[f"{wave}_Frailty_{k}" for k in keys]].to_numpy()
        part = part.dropna()
        part = part[(part.age > 180) & (part.SurvDays > part.age)].copy()
        delay = part.SurvDays-part.age
        part["y"] = (part.Died & (delay <= 180)).astype(int)
        part["exposure"] = np.minimum(180, delay)/180
        part["fi"] = part[keys].mean(axis=1)
        part["wave"] = wave
        visits.append(part)
    return pd.concat(visits, ignore_index=True), keys


def fit(train, features):
    x = train[features].to_numpy(float)
    mean = x.mean(axis=0)
    sd = x.std(axis=0)
    sd[sd < 1e-8] = 1
    X = np.column_stack([np.ones(len(x)), (x-mean)/sd])
    e, y = train.exposure.to_numpy(), train.y.to_numpy()
    def loss(b):
        z = X@b
        expected = e*np.exp(z)
        return (expected.sum()-y@z + b[1:]@b[1:]/2,
                X.T@(expected-y) + np.r_[0.,b[1:]])
    result = minimize(loss, np.zeros(X.shape[1]), method="L-BFGS-B", jac=True,
                      options=dict(ftol=1e-12, maxiter=500))
    assert result.success, result.message
    return (result.x[0]-(mean/sd)@result.x[1:], result.x[1:]/sd)


def predict(d, keys):
    predictions, weights = [], []
    forms = {"constant":[], "age_only":["age"], "fi":["fi"], "score":keys,
             "age_fi":["age","fi"], "age_score":["age"]+keys}
    for cohort, test in d.groupby("Cohort"):
        train = d[(d.Diet=="AL") & (d.Cohort!=cohort)]
        out = test[["MouseID","Generation","Cohort","Diet","age","exposure","y","wave"]].copy()
        for name, features in forms.items():
            a, w = fit(train, features)
            out[name] = a + test[features].to_numpy()@w
            if name == "score":
                weights.extend(dict(cohort=cohort, item=k, weight=v) for k,v in zip(keys,w))
        predictions.append(out)
    return pd.concat(predictions), weights


def residual(part, name):
    age = (part.age.to_numpy()-720)/180
    y = part.y.to_numpy()
    ell = np.log(part.exposure.to_numpy()) + part[name].to_numpy()
    if not y.sum() or age.max()-age.min()<0.01:
        return np.nan
    def loss(b):
        h = ell+b[0]*age
        norm = logsumexp(h)
        return y.sum()*norm-y@h, np.array([y.sum()*(np.exp(h-norm)@age)-y@age])
    sol = minimize(loss, [0.], jac=True, method="L-BFGS-B", bounds=[(-20,20)])
    return sol.x[0]


def km(part):
    alive = 1.
    for dt, sub in part[part.y==1].groupby("exposure"):
        alive *= 1-len(sub)/(part.exposure>=dt).sum()
    return alive


def summarize(d):
    rows = []
    for diet, p in d.groupby("Diet"):
        e,y=p.exposure.to_numpy(),p.y.to_numpy()
        rows.append(dict(diet=diet, visits=len(p), mice=p.MouseID.nunique(),
                         events_in_windows=y.sum(), risk180_KM=1-km(p)))
        r=rows[-1]
        for k in ("constant","age_only","fi","score","age_fi","age_score"):
            z=p[k].to_numpy()
            r["loss_"+k]=(e*np.exp(z)-y*z).mean()
            r["pred180_"+k]=(-np.expm1(-np.exp(z))).mean()
        for label, part in [("all",p), ("late",p[p.age.between(720,1080)])]:
            r["n_"+label]=len(part)
            for name in ("constant","score","age_score"):
                r["age_slope_"+label+"_"+name]=residual(part, name)
        r["gain_score_over_age_fi"]=r["loss_age_fi"]-r["loss_age_score"]
        r["gain_age_over_score"]=r["loss_score"]-r["loss_age_score"]
    return pd.DataFrame(rows).set_index("diet")


if __name__ == "__main__":
    data, keys = load()
    pred, weights = predict(data, keys)
    assert pred.age.between(180, 1300).all() and (pred.age>720).any()
    result = summarize(pred)
    pred.to_csv(OUT/"mouse-predictions.csv.gz",index=False)
    pd.DataFrame(weights).to_csv(OUT/"mouse-weights.csv",index=False)
    deletions=[]
    for gen in sorted(data.Generation.unique()):
        subset=data[data.Generation!=gen]
        p,_=predict(subset,keys)
        deletions.append(summarize(p))
    for field in ("gain_score_over_age_fi","gain_age_over_score","age_slope_all_score",
                  "age_slope_late_score"):
        a = np.stack([d.loc[result.index,field] for d in deletions])
        se = a.std(axis=0,ddof=1)*(len(a)-1)/np.sqrt(len(a))
        delta=student.ppf(.975,len(a)-1)*se
        result[field+"_lo"]=result[field]-delta
        result[field+"_hi"]=result[field]+delta
    result.to_csv(OUT/"mouse-summary.csv")
    links=pred.sort_values(["MouseID","age"]).copy()
    grouped=links.groupby("MouseID")
    links["dt"]=grouped.age.diff()/180
    links["dz"]=grouped.score.diff()
    pairs=links[links.dt>0]
    drift=[]
    for (diet,wave), q in pairs.groupby(["Diet","wave"]):
        v=q.dz.sum()/q.dt.sum()
        drift.append(dict(diet=diet,wave=wave,n=len(q), drift_per180=v,
                          effective_increment_variance=((q.dz-v*q.dt)**2).sum()/q.dt.sum()))
    pd.DataFrame(drift).to_csv(OUT/"mouse-score-changes.csv",index=False)
    print(result[["mice","visits","risk180_KM","pred180_score","age_slope_all_score",
                  "age_slope_all_score_lo","age_slope_all_score_hi","gain_score_over_age_fi"]].round(3))
