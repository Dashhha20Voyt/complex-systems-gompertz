"""Fit diet-specific survival deformations; score entire held-out enrollment cohorts."""
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "drido-frailty-clock"))
from validate import KM, score_weights, avg_score, DIETS, GRID

MODELS = ["aft", "ph", "delay", "separate", "unchanged", "median"]
SCALAR = ["aft", "ph", "delay"]
WEIGHTS = np.ones(len(GRID)) / 900
WEIGHTS[[0, -1]] /= 2


def curves(km, model, pars):
    p = np.asarray(pars)[:, None]
    if model == "aft":
        return km.at(p * GRID)
    if model == "ph":
        return km.at(GRID)**p
    return km.at(GRID - p)


def fit_scalar(km, model, grid, values, loss_coefficients):
    # Minimize empirical IPCW IBS; discard only the constant term common to all curves.
    quadratic, linear = loss_coefficients
    def best(params, predictions):
        losses = np.einsum("ij,ij,j->i", predictions, predictions, quadratic)
        losses += np.einsum("ij,j->i", predictions, linear)
        return params[np.argmin(losses)]
    initial = best(grid, values)
    if model == "delay":
        return initial
    fine = np.unique(np.clip(initial + np.arange(-20, 21)*.00025, grid[0], grid[-1]))
    return best(fine, curves(km, model, fine))


def main():
    d = pd.read_csv(OUT.parent / "drido-diet-scaling/cohort.csv")
    d["time"] = d.SurvDays - 180
    folds = tuple(sorted(d.Cohort.unique()))
    assert len(folds) == 12 and len(d) == d.MouseID.nunique() == 937
    assert (d.groupby("HID").Cohort.nunique() == 1).all()

    @lru_cache(maxsize=None)
    def fit(omitted):
        train = d[~d.Cohort.isin(omitted)]
        base = KM(train[train.Diet == "AL"])
        grids = {m: (np.arange(901) if m == "delay" else np.arange(20,601)/200)
                 for m in SCALAR}
        grids_pred = {m: curves(base, m, grids[m]) for m in SCALAR}
        result = {}
        for diet in DIETS[1:]:
            tr = train[train.Diet == diet]
            free = KM(tr)
            alive, dead = score_weights(tr, tr, GRID)
            objective = ((alive+dead)*WEIGHTS, -2*alive*WEIGHTS)
            pars = {m: fit_scalar(base, m, grids[m], grids_pred[m], objective) for m in SCALAR}
            assert .1 < pars["aft"] < 3 and .1 < pars["ph"] < 3 and pars["delay"] < 900
            predictions = {m: curves(base, m, [pars[m]])[0] for m in SCALAR}
            pars["median"] = base.quantile(.5)/free.quantile(.5)
            predictions.update(separate=free.at(GRID), unchanged=base.at(GRID), median=base.at(GRID*pars["median"]))
            for prediction in predictions.values():
                assert prediction[0] == 1 and (np.diff(prediction) <= 1e-12).all()
            result[diet] = (tr, predictions, pars)
        return result

    def run(drop=None):
        rows, params = [], []
        for test in folds:
            if test == drop:
                continue
            models = fit(tuple(sorted({test} if drop is None else {test, drop})))
            for diet, (tr, predictions, pars) in models.items():
                te = d[d.Cohort.eq(test) & d.Diet.eq(diet)]
                assert set(te.Cohort).isdisjoint(tr.Cohort)
                alive, dead = score_weights(te, tr, GRID)
                params.append(dict(cohort=test, diet=diet, **pars))
                for model, p in predictions.items():
                    brier = alive*(1-p)**2 + dead*p**2
                    for lo, hi in [(0,900), (0,450), (450,900)]:
                        rows.append(dict(cohort=test, diet=diet, model=model, lo=lo, hi=hi,
                                         n=len(te), ibs=avg_score(GRID, brier, lo, hi)))
        return pd.DataFrame(rows), pd.DataFrame(params)

    def aggregate(raw):
        raw = raw.assign(total=raw.n*raw.ibs)
        sums = raw.groupby(["lo", "hi", "diet", "model"])[["n", "total"]].sum()
        scores = (sums.total/sums.n).unstack("model").reset_index()
        overall = scores.groupby(["lo", "hi"])[MODELS].mean().reset_index().assign(diet="combined")
        return pd.concat([scores, overall]).set_index(["lo", "hi", "diet"]).sort_index()

    scores, params = run()
    sums = aggregate(scores)
    deleted = [aggregate(run(f)[0]) for f in folds]
    contrasts = []
    for model, reference in [("aft","unchanged"), ("median","unchanged"), ("aft","median"),
                             ("aft","ph"), ("aft","delay"), ("aft","separate")]:
        theta = sums[model] - sums[reference]
        reps = np.stack([s[model]-s[reference] for s in deleted])
        se = (len(folds)-1)/np.sqrt(len(folds))*np.std(reps, ddof=1, axis=0)
        half = student.ppf(.975, len(folds)-1)*se
        contrasts.append(pd.DataFrame(dict(model=model, reference=reference, diff=theta,
                                           low=theta-half, high=theta+half)))
    scores.to_csv(OUT/"fold_scores.csv", index=False)
    params.to_csv(OUT/"parameters.csv", index=False)
    sums.to_csv(OUT/"scores.csv")
    comparison = pd.concat(contrasts).reset_index()
    comparison.to_csv(OUT/"contrasts.csv", index=False)
    print(sums.loc[0,900].round(5).to_string())
    print(comparison.query("lo==0 and hi==900 and diet=='combined'").round(5).to_string(index=False))


if __name__ == "__main__":
    main()
