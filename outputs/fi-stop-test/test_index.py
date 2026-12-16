"""Leave-cohort-out comparison on the original Zhu mouse landmarks."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "fi-change-180"))
from fi_landmark import landmarks, outcomes, fit, auc, standard

EXTERNAL = {
    "Alopecia", "Loss_of_fur_colour", "Dermatitis", "Loss_of_whiskers",
    "Coat_condition", "Kyphosis", "Tail_stiffening", "Forelimb_grip_strength",
    "Hearing_loss", "Cataracts", "Corneal_capacity", "Eye_discharge_swelling",
    "Microphthalmia", "Vision_loss", "Menace_reflex", "malocclusion",
}
MODELS = {
    "controls": [], "controls_coverage": [], "fi_linear": ["fi_current"],
    "fi_curved": ["fi_current", "fi_sq"], "rate": ["fi_current", "fi_sq", "rate"],
    "blocks": ["external", "systemic"],
    "composition": ["fi_current", "fi_sq", "contrast"],
    "history": ["fi_current", "fi_sq", "contrast", "shared_external", "new_systemic"],
}
PAIRS = [
    ("controls", "fi_curved"), ("controls_coverage", "fi_curved"),
    ("fi_linear", "fi_curved"), ("fi_curved", "rate"), ("fi_curved", "blocks"),
    ("fi_curved", "composition"), ("composition", "history"),
]


def save(name, table):
    table.to_csv(OUT / (name + ".csv"), index=False, float_format="%.10g")


def blocks(d, missing):
    items = [c.removeprefix("missing_") for c in missing]
    assert EXTERNAL <= set(items)
    total = np.zeros(len(d))
    for label, names in [("external", sorted(EXTERNAL)), ("systemic", sorted(set(items)-EXTERNAL))]:
        mask = d[["missing_" + name for name in names]].to_numpy() == 0
        n = mask.sum(axis=1)
        assert (n > 0).all()
        current = np.where(mask, d[names], 0.)
        previous = np.where(mask, d[["prior_" + name for name in names]], 0.)
        d[label] = current.sum(axis=1) / n
        if label == "external":
            d["shared_external"] = np.minimum(current, previous).sum(axis=1) / n
        else:
            d["new_systemic"] = np.maximum(current - previous, 0).sum(axis=1) / n
        total += current.sum(axis=1)
    np.testing.assert_allclose(total / d.n_items, d.fi_current)
    d["fi_sq"] = d.fi_current**2
    d["contrast"] = d.systemic - d.external
    d["age_years"] = d.age_assess / 365.25
    d["age_sq"] = d.age_years**2
    d["log_gap"] = np.log(d.gap)
    d["coverage"] = d.n_items / 31


def evaluate(d, missing, keep_predictions=False):
    d = d.reset_index(drop=True)
    folds, predictions = [], []
    targets = {h: outcomes(d, h) for h in (30, 60, 180)}
    for name in sorted(d.fold.unique()):
        test = d.fold.eq(name).to_numpy()
        train = ~test
        levels = []
        for field in ("facility", "diet", "sex", "strain"):
            vals = d[field].astype(str).to_numpy()
            levels.append(vals[:, None] == np.unique(vals[train]))
        for model, extra in MODELS.items():
            literal = model == "controls"
            numeric = ["age_years", "age_sq", "log_gap"] + ([] if literal else ["coverage"]) + extra
            columns = [standard(d[numeric].to_numpy(), train), *levels]
            if not literal:
                columns.append(d[missing].to_numpy())
            X = np.column_stack(columns)
            X = X[:, X[train].std(axis=0) > 1e-8]
            for h, (y, w) in targets.items():
                coef = fit(X[train], y[train], w[train], .1)
                p = expit(coef[0] + X[test] @ coef[1:])
                yy, ww = y[test], w[test]
                obs = np.isfinite(yy)
                folds.append(dict(fold=name, horizon=h, model=model, n=len(p),
                                  deaths=(yy == 1).sum(), alive=(yy == 0).sum(), unknown=(~obs).sum(),
                                  brier=ww[obs] @ ((yy[obs]-p[obs])**2) / len(p),
                                  auc=auc(yy, ww, p), mean_risk=p.mean()))
                if keep_predictions:
                    predictions.append(pd.DataFrame(dict(id=d.id[test], fold=name, horizon=h,
                                                         model=model, outcome=yy, ipcw=ww, probability=p)))
    return pd.DataFrame(folds), predictions


def compare(scores):
    results = []
    for h, group in scores.groupby("horizon"):
        for baseline, expanded in PAIRS:
            a = group[group.model == baseline].set_index("fold")
            b = group[group.model == expanded].set_index("fold")
            for metric, delta in [("auc", b.auc-a.auc), ("brier", a.brier-b.brier)]:
                results.append(dict(horizon=h, baseline=baseline, expanded=expanded, metric=metric,
                                    gain=delta.mean(), cohorts=delta.count(), improved=(delta>0).sum()))
    return pd.DataFrame(results)


def main():
    d, missing = landmarks(include_previous=True, save_flow=False)
    assert len(d) == d.id.nunique() == 542 and d.fold.nunique() == 10
    blocks(d, missing)
    scores, pred = evaluate(d, missing, keep_predictions=True)
    results = scores.groupby(["horizon","model"], as_index=False).agg(
        n=("n","sum"), deaths=("deaths","sum"), alive=("alive","sum"), unknown=("unknown","sum"),
        auc_cohorts=("auc","count"), auc=("auc","mean"), brier=("brier","mean"),
        mean_predicted=("mean_risk","mean"))
    old = pd.read_csv(OUT.parent / "fi-change-180/summary.csv").set_index("analysis")
    for model, tag, suffix in [("fi_curved","curved_fi","baseline"), ("rate","curved_fi","rate"),
                               ("fi_linear","primary","baseline")]:
        new = results[(results.horizon == 180) & (results.model == model)].iloc[0]
        for metric in ("auc","brier"):
            np.testing.assert_allclose(new[metric], old.loc[tag, metric+"_"+suffix], atol=1e-8)
    save("scores", results)
    save("cohorts", scores)
    save("predictions", pd.concat(pred, ignore_index=True))
    paired = compare(scores)
    replicates = []
    for dropped in sorted(d.fold.unique()):
        reduced, _ = evaluate(d.loc[d.fold.ne(dropped)], missing)
        replicates.append(compare(reduced).assign(omitted=dropped))
    replicates = pd.concat(replicates, ignore_index=True)
    save("jackknife", replicates)
    keys = ["horizon", "baseline", "expanded", "metric"]
    spread = replicates.groupby(keys).gain.agg(["std", "count"]).reset_index()
    paired = paired.merge(spread, on=keys, validate="one_to_one")
    assert (paired["count"] == 10).all()
    se = paired["std"] * (paired["count"] - 1) / np.sqrt(paired["count"])
    radius = student.ppf(.975, paired["count"] - 1) * se
    paired["low95"] = paired.gain-radius
    paired["high95"] = paired.gain+radius
    save("contrasts", paired.drop(columns=["std","count"]))
    print(results.round(5).to_string(index=False))
    print("Pearson correlation of FI with two-visit change and rate:",
          d.fi_current.corr(d.fi_current-d.fi_previous), d.fi_current.corr(d.rate))


if __name__ == "__main__":
    main()
