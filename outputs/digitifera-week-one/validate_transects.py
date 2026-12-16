"""Landmark prediction for the Palau cohort. Python 3, numpy, pandas, scipy.

python validate_transects.py colonies.csv results_folder [--environment depth wave_index]

One row per outplant: colony_id, transect, protection, area0, area7, status7,
status425. Use the same planar area units for both dates. Standardize status to
alive/dead/missing/unknown. Once verified dead, the endpoint is dead even if a
later census did not revisit the unit. A lost unit with unresolved fate is missing.
Optional numeric environmental covariates must be known by day 7. A single
reef and a single deployment do not identify a between-reef or a storm effect.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit


def predict(train, test, variables, levels):
    # Separate baseline for each protection group. All contrasts, centers and
    # scales are estimated on training colonies with verified endpoint only.
    groups = train.protection.to_numpy()[:, None] == levels
    test_groups = test.protection.to_numpy()[:, None] == levels
    if not groups.any(axis=0).all():
        raise ValueError("A protection group has no verified outcomes in the training fold.")
    x = groups.astype(float)
    xt = test_groups.astype(float)
    for column in variables:
        centers = train.groupby("protection")[column].mean()
        v = (train[column] - train.protection.map(centers)).to_numpy()
        scale = np.sqrt(np.mean(v**2))
        if scale > 1e-12:
            x = np.column_stack((x, v / scale))
            xt = np.column_stack((xt, (test[column] - test.protection.map(centers)) / scale))
    y = train.status425.eq("alive").to_numpy(float)
    k = len(levels)

    def objective(b):
        z = x @ b
        # Half a success and half a failure per group at its covariate center.
        # Weak, prespecified ridge on slopes keeps sparse folds finite.
        loss = np.sum(np.logaddexp(0, z) - y*z)
        loss += np.sum(np.logaddexp(0, b[:k]) - .5*b[:k]) + .5*np.sum((b[k:]/2.5)**2)
        grad = x.T @ (expit(z) - y)
        grad[:k] += expit(b[:k]) - .5
        grad[k:] += b[k:]/2.5**2
        return loss, grad

    fit = minimize(objective, np.zeros(x.shape[1]), jac=True, method="L-BFGS-B")
    if not fit.success:
        raise RuntimeError(fit.message)
    return expit(xt @ fit.x)


def validate(raw, environment):
    data = raw.copy()
    required = ["colony_id", "transect", "protection", "area0", "area7", "status7", "status425"]
    if set(environment).intersection(required + ["retained"]):
        raise ValueError("Environmental columns must be distinct from design, outcome and tissue columns.")
    if data.colony_id.isna().any() or data.colony_id.duplicated().any():
        raise ValueError("Need one globally unique ID per outplant.")
    for status in ["status7", "status425"]:
        data[status] = data[status].fillna("unknown").astype(str).str.strip().str.lower()
        if not data[status].isin(["alive","dead","unknown","missing"]).all():
            raise ValueError(f"Unrecognized status in {status}.")
    if ((data.status7 == "dead") & (data.status425 == "alive")).any():
        raise ValueError("Alive after a recorded death: check the census history.")
    alive = data.loc[data.status7 == "alive"].copy()
    for col in ["area0","area7",*environment]:
        alive[col] = pd.to_numeric(alive[col], errors="raise")
    ok = alive.area0.gt(0) & alive.area7.ge(0)
    ok &= np.isfinite(alive[["area0","area7",*environment]]).all(axis=1)
    ok &= alive[["transect","protection"]].notna().all(axis=1)
    eligible = alive.loc[ok].copy()
    eligible["retained"] = eligible.area7 / eligible.area0
    folds = []
    for transect, test in eligible.groupby("transect"):
        train = eligible.loc[(eligible.transect != transect) & eligible.status425.isin(["alive","dead"])]
        if train.empty:
            raise ValueError("No training outcomes for a held-out transect.")
        levels = np.union1d(train.protection.unique(), test.protection.unique())
        out = test[["colony_id","transect","protection","retained","status425"]].copy()
        out["baseline"] = predict(train, test, environment, levels)
        out["plus_tissue"] = predict(train, test, [*environment, "retained"], levels)
        # Positive difference favors the tissue model. For missing fates, bound
        # the paired difference by evaluating both possible outcomes, keeping
        # both predictions fixed and assigning the SAME outcome to both.
        d0 = out.baseline**2 - out.plus_tissue**2
        d1 = (1-out.baseline)**2 - (1-out.plus_tissue)**2
        observed = np.select([out.status425 == "alive",out.status425 == "dead"],[d1,d0],default=np.nan)
        out["gain_known"] = observed
        out["gain_lower"] = np.where(np.isnan(observed), np.minimum(d0,d1), observed)
        out["gain_upper"] = np.where(np.isnan(observed), np.maximum(d0,d1), observed)
        folds.append(out)
    if not folds:
        raise ValueError("No evaluable day-7 survivors.")
    predictions = pd.concat(folds,ignore_index=True)
    counts = dict(initial=len(data), alive_day7=len(alive), complete_predictors=len(eligible),
                  known_day425=int(predictions.gain_known.notna().sum()))
    return predictions, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--environment",nargs="*",default=[])
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        raise SystemExit("Use an empty output directory to avoid overwriting a previous run.")
    raw = pd.read_csv(args.data)
    predictions, counts = validate(raw,args.environment)
    args.output.mkdir(parents=True,exist_ok=True)
    predictions.to_csv(args.output/"colony_predictions.csv",index=False)
    for group in [["transect"],["transect","protection"]]:
        summary = predictions.groupby(group).agg(n=("colony_id","size"),known=("gain_known","count"),
                     gain_known=("gain_known","mean"),gain_lower=("gain_lower","mean"),gain_upper=("gain_upper","mean"))
        summary.to_csv(args.output/("_".join(group)+"_scores.csv"))
        if len(group) == 1:
            print(summary.to_string())
            print("Equally weighted transects, Brier gain range including missing fates:",
                  summary[["gain_lower","gain_upper"]].mean().to_dict())
    print("Cohort flow:",counts)
