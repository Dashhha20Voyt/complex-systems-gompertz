"""Out-of-cohort forecasts of survival from early change in the frailty index."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
DIETS = ["AL", "1D", "2D", "20", "40"]
GRID = np.arange(901, dtype=float)
MODELS = ["frailty", "control", "median"]


class KM:
    def __init__(self, group, censor=False):
        time, code = np.unique(group.time, return_inverse=True)
        total = np.bincount(code)
        deaths = np.bincount(code, weights=group.Died)
        risk = total[::-1].cumsum()[::-1]
        # On an observed day deaths precede tied censorings.
        if censor:
            risk = risk - deaths
            deaths = total - deaths
        h = np.divide(deaths, risk, out=np.zeros(len(time)), where=risk > 0)
        self.time = time
        self.s = np.r_[1., np.cumprod(1. - h)]

    def at(self, t, side="right"):
        return self.s[np.searchsorted(self.time, t, side=side)]

    def quantile(self, p):
        return self.time[np.flatnonzero(self.s[1:] <= 1 - p + 1e-12)[0]]


def input_data():
    v = pd.read_csv(OUT / "visits.csv").sort_values(["MouseID", "measured"])
    assert v.measured.between(300, 600).all()
    assert not v.duplicated(["MouseID", "measured"]).any()
    pairs = v.groupby(["Cohort", "Diet", "HID", "MouseID"]).agg(
        age1=("measured", "first"), age2=("measured", "last"),
        fi1=("value", "first"), fi2=("value", "last")).reset_index()
    pairs = pairs[pairs.age1 < pairs.age2].copy()
    pairs["slope"] = (pairs.fi2 - pairs.fi1) / (pairs.age2 - pairs.age1)
    slopes = pairs.groupby(["Cohort", "Diet", "HID"]).slope.mean().groupby(
        ["Cohort", "Diet"]).mean().unstack()
    # Keep enrollment cohorts with no pairs inside the fixed age window as
    # validation targets. They supply no physiological slope in training.
    slopes = slopes.reindex(sorted(v.Cohort.unique()))
    assert slopes.shape == (12, 5) and slopes.count().min() >= 2
    survival = pd.read_csv(OUT.parent / "drido-diet-scaling/cohort.csv")
    assert survival.MouseID.is_unique and len(survival) == 937 and survival.Died.sum() == 924
    verify = pairs[["MouseID", "Cohort", "Diet", "HID"]].merge(
        survival[["MouseID", "Cohort", "Diet", "HID"]], validate="one_to_one")
    assert len(verify) == len(pairs)
    return pairs, slopes, survival.assign(time=survival.SurvDays - 180)


def score_weights(test, train, grid):
    censor = KM(train, censor=True)
    t = test.time.to_numpy()
    event = test.Died.to_numpy()
    g = censor.at(grid)
    g_at_event = censor.at(t[event], side="left")
    assert (g > 0).all() and (g_at_event > 0).all()
    alive = (t[:, None] > grid).mean(axis=0) / g
    dead = ((t[event, None] <= grid) / g_at_event[:, None]).sum(axis=0) / len(t)
    return alive, dead


def avg_score(grid, values, start, end):
    mask = (grid >= start) & (grid <= end)
    return np.trapezoid(values[mask], grid[mask]) / (end - start)


def evaluate(slopes, data, keep_curves=False):
    scores, rates, curves = [], [], {}
    for fold in sorted(slopes.index):
        train, test = data[data.Cohort != fold], data[data.Cohort == fold]
        assert not set(train.HID) & set(test.HID)
        raw = slopes.drop(index=fold).mean()
        baseline = KM(train[train.Diet == "AL"])
        for diet in DIETS:
            tr, te = train[train.Diet == diet], test[test.Diet == diet]
            phys = raw[diet] / raw.AL if raw.AL > 0 and raw[diet] > 0 else np.nan
            median = baseline.quantile(.5) / KM(tr).quantile(.5)
            rates.append((fold, diet, raw[diet], raw.AL, phys, median, len(te)))
            for start in [0, 420]:
                subset = te[te.time > start]
                grid = GRID[GRID >= start]
                alive, dead = score_weights(subset, tr[tr.time > start], grid)
                for model, speed in zip(MODELS, [phys, 1., median]):
                    if not np.isfinite(speed):
                        continue
                    if start == 0 and keep_curves:
                        curves[(diet, fold, model)] = (len(te), baseline, speed)
                    pred = baseline.at(grid * speed)
                    if start > 0:
                        at_start = baseline.at(start * speed)
                        if at_start == 0:
                            continue
                        pred = pred / at_start
                    bs = alive * (1 - pred)**2 + dead * pred**2
                    windows = [(0, 900), (0, 450), (450, 900)] if start == 0 else [(420, 900)]
                    for lo, hi in windows:
                        scores.append((fold, diet, model, lo, hi, len(subset),
                                       avg_score(grid, bs, lo, hi)))
    rate = pd.DataFrame(rates, columns=["cohort", "diet", "slope", "control_slope",
                                        "c_frailty", "c_median_train", "n_test"])
    score = pd.DataFrame(scores, columns=["cohort", "diet", "model", "lo", "hi", "n", "ibs"])
    return rate, score, curves


def aggregate(scores):
    keys = ["cohort", "diet", "lo", "hi", "n"]
    wide = scores.pivot(index=keys, columns="model", values="ibs").reset_index()
    records = []
    for setting in ["evaluable", "fallback"]:
        w = wide.copy()
        if setting == "evaluable":
            w = w.dropna(subset=MODELS)
        else:
            w["frailty"] = w.frailty.fillna(w.control)
        for (lo, hi), window in w.groupby(["lo", "hi"]):
            interventions = []
            for diet, group in window.groupby("diet"):
                means = np.average(group[MODELS], weights=group.n, axis=0)
                records.append((setting, lo, hi, diet, group.n.sum(), len(group), *means))
                if diet != "AL":
                    interventions.append((means, group.n.sum()))
            records.append((setting, lo, hi, "combined", sum(x[1] for x in interventions),
                            window.cohort.nunique(), *np.mean([x[0] for x in interventions], axis=0)))
    summary = pd.DataFrame(records, columns=["setting", "lo", "hi", "diet", "mice", "folds", *MODELS])
    summary["diff_vs_control"] = summary.frailty - summary.control
    summary["diff_vs_median"] = summary.frailty - summary["median"]
    return summary


def calibration(data, curves):
    summaries, plot_data = [], []
    for diet in DIETS:
        folds = [f for f in data.Cohort.unique() if (diet, f, "frailty") in curves]
        sample = data[data.Diet.eq(diet) & data.Cohort.isin(folds)]
        observed = KM(sample)
        cub = {"observed": observed.at(GRID)}
        for model in MODELS:
            forecasts = [curves[(diet, f, model)] for f in folds]
            times = np.unique(np.concatenate([km.time / c for n, km, c in forecasts]))
            weights = [n for n, km, c in forecasts]
            def mixture(t):
                return np.average([km.at(np.nextafter(t * c, np.inf)) for n, km, c in forecasts],
                                  axis=0, weights=weights)
            survival = mixture(times)
            cub[model] = mixture(GRID)
            for p in [.25, .5, .75]:
                reached = np.flatnonzero(survival <= 1 - p + 1e-12)
                pred = times[reached[0]] if reached.size else np.nan
                obs = observed.quantile(p)
                summaries.append((diet, model, len(folds), len(sample), p, pred, obs,
                                  pred - obs, pred > sample.time.max()))
        plot_data.append(pd.DataFrame({"diet": diet, "day": GRID, **cub}))
    cols = ["diet", "model", "folds", "n", "p", "predicted", "observed", "error", "beyond_followup"]
    return pd.DataFrame(summaries, columns=cols), pd.concat(plot_data)


def save(name, table):
    table.to_csv(OUT / (name + ".csv"), index=False, float_format="%.17g")


def main():
    pairs, slopes, data = input_data()
    rates, scores, curves = evaluate(slopes, data, keep_curves=True)
    summary = aggregate(scores)
    idx = ["setting", "lo", "hi", "diet"]
    summary = summary.set_index(idx)
    leave = []
    for omitted in slopes.index:
        _, s, _ = evaluate(slopes.drop(index=omitted), data[data.Cohort != omitted])
        leave.append(aggregate(s).set_index(idx).reindex(summary.index))
    for col in ["diff_vs_control", "diff_vs_median"]:
        vals = np.stack([s[col].to_numpy() for s in leave])
        half = student.ppf(.975, len(leave)-1) * (len(leave)-1) / np.sqrt(len(leave)) * vals.std(0, ddof=1)
        summary[col + "_lo"] = summary[col] - half
        summary[col + "_hi"] = summary[col] + half
    summary = summary.reset_index()
    qs, lines = calibration(data, curves)
    stats = pd.DataFrame({"slope_per100days": 100 * slopes.mean(),
                         "c_all_fi": slopes.mean() / slopes.AL.mean(),
                         "pairs": pairs.groupby("Diet").size()})
    for diet in DIETS:
        r = rates[rates.diet == diet]
        stats.loc[diet, ["min_speed_oof", "max_speed_oof", "valid_folds"]] = [
            r.c_frailty.min(), r.c_frailty.max(), r.c_frailty.count()]
    save("physiological_rates", stats.rename_axis("diet").reset_index())
    save("paired_visits", pairs)
    save("fold_rates", rates)
    save("fold_scores", scores)
    save("scores", summary)
    save("quantiles", qs)
    save("curves", lines)
    print(stats.round(4))
    print(summary.query("lo==0 and hi==900 and setting=='evaluable'").round(4).to_string(index=False))
    print(qs.query("p==.5 and model=='frailty'").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
