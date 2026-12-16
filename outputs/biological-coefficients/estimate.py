"""Independent-lineage moments, reference calibration and geographically blocked validation.

Run with Python, numpy and pandas from any directory. Source files are the
project's archived public data. All estimates are per census interval.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd


OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
sys.path.insert(0, str(ROOT / "coral-reserve-law"))
from analysis import KEY, load as load_coral


def coral(study):
    data, ages = load_coral(study)
    data = data.sort_values(KEY + ["age"])
    # Never re-enter a colony after its first recorded death. No future
    # information is used to exclude a still living colony at baseline.
    data["previously_dead"] = (data.alive.eq(0).groupby([data[k] for k in KEY])
                               .transform(lambda x: x.shift(fill_value=False).cummax()))
    out = []
    for start, end in zip(ages, ages[1:]):
        initial = data[(data.age == start) & (data.alive == 1) & data.n.gt(0)
                       & ~data.previously_dead]
        # Light experiment 1 was scheduled to end after the third census.
        if study == "light" and end == 4:
            initial = initial[initial.expt == 2]
        final = data[data.age == end][KEY + ["n", "alive"]].rename(columns={"n": "y"})
        step = initial.drop(columns="alive").merge(final, how="left", on=KEY,
                                                    validate="one_to_one")
        step["death"] = 1 - step.alive
        step["period"] = start
        step["age_class"] = "cohort"
        out.append(step.rename(columns={"climate": "env", "tank": "block", "expt": "series"}))
    return pd.concat(out, ignore_index=True).assign(study=study)


def plant():
    source = ROOT / "organism-history" / "inputs" / "Quarles_Size and Physiology Data.csv"
    d = pd.read_csv(source, sep="\t", usecols=range(11), na_values=[".", ". "])
    d = d[d.Individual.ne(90)].rename(columns={"# Rosettes": "n", "Month": "period",
        "Competition Treatment": "env", "Age": "age_class"}).sort_values(["Individual", "period"])
    assert not d.duplicated(["Individual", "period"]).any()
    d["block"] = d.Block.str[0]
    grouped = d.groupby("Individual")
    d["y"] = grouped.n.shift(-1)
    d["death"] = grouped.Mortality.shift(-1).map({"alive": 0.0, "dead": 1.0})
    assert ((grouped.period.shift(-1) - d.period).dropna() == 1).all()
    return d[d.Mortality.eq("alive") & d.n.gt(0) & d.period.lt(13)].assign(study="plant", series=1)


STRATA = ["study", "series", "env", "period", "age_class"]


def ratio(a, b):
    return a / b if np.isfinite(b) and b > 0 else np.nan


def interior(p):
    return np.isfinite(p) and 0 <= p < 1


def estimate(d):
    positive = d[d.death.eq(0) & d.y.gt(0)]
    one = positive.loc[positive.n.eq(1), "y"]
    two = positive.loc[positive.n.eq(2), "y"]
    # A missing next status is not a recorded failure.
    q1 = d.loc[d.n.eq(1), "death"].mean()
    q2 = d.loc[d.n.eq(2), "death"].mean()
    a1, a2 = (one == 1).mean(), (two == 1).mean()
    p = ratio(2 * one.mean(), two.mean()) - 1
    count_p = ratio(a2, 2 * a1 - a2)
    inv_p = ratio(q1 - q2, 1 - q1)
    inv_u = ratio(q1 - inv_p, 1 - inv_p) if interior(inv_p) else np.nan
    anchor_u = ratio(q1 - p, 1 - p) if interior(p) else np.nan
    # A sensitivity fit: match donor q1 exactly and select the admissible
    # p nearest to the independently computed (raw) moment estimate.
    bounded_p = np.clip(p, 0, q1) if np.isfinite(p) and np.isfinite(q1) else np.nan
    bounded_u = ratio(q1-bounded_p, 1-bounded_p) if interior(bounded_p) else np.nan
    return dict(pos1=len(one), pos2=len(two), mean1=one.mean(), mean2=two.mean(),
                freq1=a1, freq2=a2, mean_p=p, count_p=count_p, anchor_n=d.loc[d.n.eq(1),"death"].count(),
                q1=q1, q2=q2, anchor_u=anchor_u, inv_p=inv_p, inv_u=inv_u,
                bounded_p=bounded_p, bounded_u=bounded_u,
                baseline=d.death.mean(), zero_alive=int((d.death.eq(0) & d.y.eq(0)).sum()),
                alive_missing_count=int((d.death.eq(0) & d.y.isna()).sum()))


def risk(n, p, u):
    if not interior(p) or not np.isfinite(u) or not 0 <= u <= 1:
        return np.full(len(n), np.nan)
    return u + (1 - u) * p**n


def cross_validate(data):
    fits, cell_scores, all_fits = [], [], []
    for labels, stratum in data.groupby(STRATA, sort=True):
        context = dict(zip(STRATA, labels))
        all_fits.append(context | estimate(stratum) | {"blocks": stratum.block.nunique()})
        for block, target in stratum.groupby("block"):
            donor = stratum[stratum.block != block]
            coef = estimate(donor)
            fits.append(context | {"block": block, "n_target": len(target),
                                   "donor_blocks": donor.block.nunique()} | coef)
            n = target.n.to_numpy()
            y = target.death.to_numpy()
            scored = np.isfinite(y)
            models = {
                "baseline": np.repeat(coef["baseline"], len(n)),
                "independent": risk(n, coef["mean_p"], 0),
                "anchored": risk(n, coef["mean_p"], coef["anchor_u"]),
                "inverted": risk(n, coef["inv_p"], coef["inv_u"]),
                "bounded": (np.ones(len(n)) if coef["q1"] == 1 else
                            risk(n, coef["bounded_p"], coef["bounded_u"]))
            }
            for name, predicted in models.items():
                usable = scored & np.isfinite(predicted)
                if not usable.any():
                    continue
                observation, forecast = y[usable], predicted[usable]
                base = coef["baseline"]
                cell_scores.append(context | {"block": block, "model": name, "n": len(observation),
                    "deaths": int(observation.sum()), "predicted": forecast.mean(), "observed": observation.mean(),
                    "baseline": base, "sse": ((forecast - observation)**2).sum(),
                    "base_sse": ((base - observation)**2).sum()})
    return pd.DataFrame(fits), pd.DataFrame(cell_scores), pd.DataFrame(all_fits)


def directions(cells):
    pieces = []
    for study, g in cells.groupby("study"):
        if study == "sediment":
            continue  # only one interval
        if study == "light":
            index = ["series", "env", "block", "model", "age_class"]
            pairs = [(1, 2), (2, 3)]
            var = "period"
        else:
            index = ["series", "env", "block", "model", "period"]
            pairs = [("young", "old")]
            var = "age_class"
        for first, last in pairs:
            left, right = g[g[var] == first], g[g[var] == last]
            merged = left.merge(right, on=index, suffixes=("_early", "_late"), validate="one_to_one")
            for col in ["predicted", "observed", "baseline"]:
                merged[col + "_change"] = merged[col + "_late"] - merged[col + "_early"]
            pieces.append(merged[index + ["predicted_change", "observed_change", "baseline_change"]]
                          .assign(study=study, comparison=f"{first}-{last}"))
    return pd.concat(pieces, ignore_index=True)


def main():
    d = pd.concat([coral("sediment"), coral("light"), plant()], ignore_index=True)
    f, c, a = cross_validate(d)
    dirs = directions(c)
    for name, df in {"fits":f, "cells":c, "strata":a, "direction":dirs}.items():
        df.to_csv(OUT / (name + ".csv"), index=False, float_format="%.10g")
    print("COVERAGE", d.groupby("study").death.agg(["size", "count", "sum"]))
    print("METHOD         population scored, Brier and matched baseline")
    summaries = []
    for (study, model), group in c.groupby(["study","model"]):
        n = group.n.sum()
        summaries.append(dict(study=study, model=model, n=n, cells=len(group), brier=group.sse.sum()/n,
                              base_brier=group.base_sse.sum()/n))
    summary = pd.DataFrame(summaries)
    print(summary.to_string(index=False))
    summary.to_csv(OUT / "scores.csv", index=False, float_format="%.10g")
    for study,g in a.groupby("study"):
        ok1 = g.mean_p.map(interior)
        ok2 = g.count_p.map(interior)
        print(study, "strata",len(g),"defined",g.mean_p.notna().sum(),
              "in range (mean, count, both)",ok1.sum(),ok2.sum(),(ok1&ok2).sum())
    return f, c, a


if __name__ == "__main__":
    main()
