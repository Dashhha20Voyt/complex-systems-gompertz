"""Verify held-out outcomes cannot affect their predictions and audit the shape claim."""
import numpy as np
import pandas as pd
from analyze import OUT, KEY, cv, plant


def mean_by_species(frame, cols):
    cells = frame.groupby(KEY)[cols].mean()
    return cells.groupby(["series", "sp"]).mean().groupby("series").mean()


def main():
    p = pd.read_csv(OUT / "predictions.csv")
    tr = pd.read_csv(OUT / "physiology.csv")
    observed = pd.read_csv(OUT / "observations.csv")
    q = pd.read_csv(OUT / "quantiles.csv").merge(p[KEY].drop_duplicates(), on=KEY)
    forecast_columns = ["clock", "unity", "scale_only", "environment"]
    for series in p.series.unique():
        target = sorted(p.loc[p.series == series, "sp"].unique())[0]
        changed = observed.copy()
        mask = (changed.sp == target) & (changed.series == series)
        changed.loc[mask, "obs"] = 1 - changed.loc[mask, "obs"]
        replay, _ = cv(series, tr, changed, None)
        keys = KEY + ["visit"]
        paired = p.loc[(p.series == series) & (p.sp == target)].merge(
            replay[replay.sp == target], on=keys, validate="one_to_one", suffixes=("", "_changed"))
        assert len(paired) == ((p.series == series) & (p.sp == target)).sum()
        np.testing.assert_allclose(paired[forecast_columns],
                                   paired[[c + "_changed" for c in forecast_columns]],
                                   rtol=0, atol=1e-10)
    for c in ["environment", "clock"]:
        p[c + "_max"] = np.maximum(abs(p[c] - p.lo), abs(p[c] - p.hi))
        p[c + "_min"] = np.maximum.reduce([p[c]-p.hi, p.lo-p[c], np.zeros(len(p))])
    print(mean_by_species(p, ["environment_min", "environment_max", "clock_min", "clock_max"]))
    z = q.pivot(index=KEY, columns="prob", values=["ql","qu","predicted"])
    diag = pd.DataFrame(index=z.index)
    diag["iq_ratio_model"] = z["predicted", .75] / z["predicted", .25]
    diag["iq_ratio_lower"] = z["ql", .75] / z["qu", .25]
    diag["iq_ratio_upper"] = z["qu", .75] / z["ql", .25].replace(0, np.nan)
    diag["model_too_narrow"] = diag.iq_ratio_lower > diag.iq_ratio_model
    diag["median_lower"] = z["ql", .5]
    diag["median_upper"] = z["qu", .5]
    diag["median_model"] = z["predicted", .5]
    diag = diag.join(tr.set_index(KEY).raw_size_iq_ratio)
    diag["raw_size_too_narrow"] = diag.iq_ratio_lower > diag.raw_size_iq_ratio
    diag.to_csv(OUT / "shape_check.csv")
    print(diag.groupby(level="series").model_too_narrow.agg(["sum", "count"]))
    print(diag.groupby(level="series").agg(raw_size_min=("raw_size_iq_ratio","min"),
          raw_size_max=("raw_size_iq_ratio","max"), too_narrow=("raw_size_too_narrow","sum")))
    # Secondary adjustment for the four canopy readings at the start of follow-up.
    traits, rows, _ = plant(canopy=True)
    tr = pd.DataFrame(traits)
    tr["eligible"] = (tr.n_trait >= 5) & (tr.n_test >= 8) & (tr.s > 0) & (tr.v > 0)
    tr["lt"] = tr.m - np.log(tr.v.where(tr.v > 0))
    pred, _ = cv("tree", tr, pd.DataFrame(rows), None)
    tr.groupby("env").eligible.sum().rename("eligible_species").to_csv(OUT / "canopy_coverage.csv")
    if pred.empty:
        pred=pd.DataFrame(columns=p.columns)
    pred.to_csv(OUT / "canopy_predictions.csv", index=False)
    print("Plot and canopy strata", len(pred), "rows", pred.sp.nunique(),
          "species",len(pred[KEY].drop_duplicates()), "cells")
    if not pred.empty:
        for c in ["environment","clock"]:
            pred[c + "_mae"] = abs(pred[c] - pred.obs)
        print(mean_by_species(pred, ["clock_mae","environment_mae"]))
    print("Held-out outcome perturbation checks passed.")


if __name__ == "__main__":
    main()
