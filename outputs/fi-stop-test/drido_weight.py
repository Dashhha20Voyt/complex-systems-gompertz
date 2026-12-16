"""Transfer the state-versus-rate comparison to measured weights in DRiDO."""
from pathlib import Path
import hashlib
import pickle
import pickletools
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

from test_index import OUT, auc, fit, outcomes, save, standard

SOURCE = OUT.parent.parent / "work/drido-stop-test"
COMMIT = "5e5604dca5838974bc105510133530edacd22f56"
HASHES = {
    "body_weight.raw.pkl": "fa5139e5bbe1e4fa4f27d93a8f2a0edf0e6e1de1b3bbe275430ca145e77894cc",
    "lifespan.csv": "0f3d39413d232c907af5890ae03479fa2f8b6719eb0a8417cce459a9cbc12d1a",
}


def source_tables():
    SOURCE.mkdir(exist_ok=True, parents=True)
    for name, digest in HASHES.items():
        path = SOURCE / name
        if not path.exists():
            url = f"https://raw.githubusercontent.com/calico/do_bwd/{COMMIT}/data/{name}"
            with urlopen(url, timeout=60) as response:
                data = response.read()
            assert hashlib.sha256(data).hexdigest() == digest
            path.write_bytes(data)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    data = (SOURCE / "body_weight.raw.pkl").read_bytes()
    allowed = {"MEMOIZE","MARK","APPENDS","EMPTY_LIST","BINFLOAT","LONG_BINGET","BININT2",
               "BININT1","SHORT_BINUNICODE","BINGET","FRAME","PROTO","STOP"}
    assert all(op.name in allowed for op, _, _ in pickletools.genops(data))
    readings = pd.DataFrame(pickle.loads(data), columns=["MouseID","age","weight"])
    info = pd.read_csv(SOURCE / "lifespan.csv")
    assert info.MouseID.is_unique and info.Died.dtype == bool
    matched = readings.merge(info[["MouseID"]], on="MouseID", validate="many_to_one")
    assert np.isfinite(matched[["age","weight"]]).all().all() and (matched.weight>0).all()
    weights = matched.groupby(["MouseID","age"], as_index=False).weight.mean()
    return weights, info


def load():
    weights, info = source_tables()
    eligible = info[info.SurvDays>600]
    latest = weights[weights.age.between(586,600)].sort_values("age").drop_duplicates("MouseID", keep="last")
    prior = weights.merge(latest.rename(columns={"age":"age_current","weight":"current"}), on="MouseID")
    prior["gap"] = prior.age_current - prior.age
    prior["distance"] = (prior.gap-30).abs()
    pairs = prior[prior.distance<=7].sort_values(["distance","age"]).drop_duplicates("MouseID")
    d = eligible.merge(pairs, on="MouseID", validate="one_to_one").reset_index(drop=True)
    d["days"] = d.SurvDays-600
    d["event"] = d.Died
    d["fold"] = d.Generation
    d["lag"] = 600-d.age_current
    d["log_gap"] = np.log(d.gap)
    d["w_sq"] = d.current**2
    d["rate"] = 30*(d.current-d.weight)/d.gap
    print("Source, at risk, with current weight, with both:",
          len(info),len(eligible),eligible.MouseID.isin(latest.MouseID).sum(),len(d))
    assert d.fold.nunique()==6 and set(d.Diet.unique())=={"AL","1D","2D","20","40"}
    return d


def strat_auc(y,w,p,diet):
    numerator = denominator = 0.
    for level in np.unique(diet):
        test = diet==level
        mass = w[test & (y==1)].sum()*w[test & (y==0)].sum()
        if mass>0:
            numerator += mass*auc(y[test],w[test],p[test])
            denominator += mass
    return numerator/denominator if denominator else np.nan


def validate(d, save_predictions=False):
    d = d.reset_index(drop=True)
    sub = d.assign(event=d.event & d.COE.ne("Missing (MSG)"))
    ys, ws = outcomes(d, 180)
    clean_y, clean_w = outcomes(sub, 180)
    found_y = clean_y.copy()
    found_y[(clean_y==1) & d.COE.ne("Found Dead (FD)").to_numpy()] = 0.
    targets = {"reported":(ys,ws), "censor_missing":(clean_y,clean_w),
               "found_dead":(found_y,clean_w)}
    scores, predictions = [], []
    for fold in sorted(d.fold.unique()):
        test = d.fold.eq(fold).to_numpy()
        train = ~test
        diet = d.Diet.to_numpy()
        for model, extra in {"controls":[], "weight":["current","w_sq"],
                             "rate":["current","w_sq","rate"]}.items():
            features = standard(d[["lag","log_gap"]+extra].to_numpy(), train)
            X = np.column_stack([features, diet[:,None]==np.unique(diet[train])])
            X = X[:, X[train].std(axis=0)>1e-8]
            for endpoint,(y,w) in targets.items():
                coef = fit(X[train],y[train],w[train],.1)
                p = expit(coef[0]+X[test]@coef[1:])
                yy,ww = y[test],w[test]
                obs = np.isfinite(yy)
                scores.append(dict(fold=fold,endpoint=endpoint,model=model,n=len(p),
                                   events=(yy==1).sum(),unknown=(~obs).sum(),
                                   brier=ww[obs]@((yy[obs]-p[obs])**2)/len(p),
                                   auc=auc(yy,ww,p), auc_within_diet=strat_auc(yy,ww,p,diet[test])))
                if save_predictions:
                    predictions.append(pd.DataFrame(dict(id=d.MouseID[test], fold=fold,
                        diet=d.Diet[test], endpoint=endpoint, model=model, outcome=yy, ipcw=ww, probability=p)))
    return pd.DataFrame(scores),predictions


def gains(table):
    means = table.groupby(["endpoint","model"])[["brier","auc","auc_within_diet"]].mean()
    comparisons = []
    for baseline in ["weight","controls"]:
        delta = means.xs("rate",level="model") - means.xs(baseline,level="model")
        delta["brier"] *= -1
        comparison = delta.stack().rename("gain").rename_axis(["endpoint","metric"]).reset_index()
        comparisons.append(comparison.assign(baseline=baseline))
    return pd.concat(comparisons, ignore_index=True)


def main():
    d = load()
    scores, preds = validate(d, True)
    save("drido_cohorts", scores)
    save("drido_predictions", pd.concat(preds, ignore_index=True))
    summary = scores.groupby(["endpoint","model"],as_index=False).agg(
        n=("n","sum"),events=("events","sum"), unknown=("unknown","sum"),
        auc=("auc","mean"),brier=("brier","mean"),auc_within_diet=("auc_within_diet","mean"))
    save("drido_scores",summary)
    gain = gains(scores)
    reps = []
    for fold in sorted(d.fold.unique()):
        results, _ = validate(d[d.fold!=fold])
        reps.append(gains(results).assign(omitted=fold))
    reps = pd.concat(reps, ignore_index=True)
    keys = ["endpoint","metric","baseline"]
    spread = reps.groupby(keys).gain.std().rename("sd").reset_index()
    gain = gain.merge(spread,on=keys,validate="one_to_one")
    radius = student.ppf(.975,5)*gain.sd*5/np.sqrt(6)
    gain["low95"],gain["high95"] = gain.gain-radius,gain.gain+radius
    save("drido_contrasts",gain.drop(columns="sd"))
    print(summary.round(5).to_string(index=False))
    print(gain.round(5).to_string(index=False))


if __name__ == "__main__":
    main()
