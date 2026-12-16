"""Reproduce the coral check. Run with numpy, pandas and openpyxl.

Doropoulos et al., Dryad doi:10.5061/dryad.rj653, unmodified XLSX alongside
this script. Penin et al. (2011) report rounded percentages on page 261.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
WORKBOOK = ROOT / "Doropoulos.xlsx"
SHEET = "FieldExp2_Exp2a_Figs 6&7"
assert hashlib.md5(WORKBOOK.read_bytes()).hexdigest() == "a504b504fa046117125fca4e80214d67"
frame = pd.read_excel(WORKBOOK, sheet_name=SHEET, header=3)
days = pd.read_excel(WORKBOOK, sheet_name=SHEET, header=None, nrows=1).iloc[0, 4:19].to_numpy(dtype=int)
visits = [f"S{i}" for i in range(1, len(days) + 1)]
indicators = frame[visits].to_numpy()
assert np.isin(indicators, [0, 1]).all() and np.all(indicators[:, 0] == 1)
assert np.all(np.diff(indicators, axis=1) <= 0)
assert frame.groupby("Tilenumber")[["Cohort", "Exclusion"]].nunique().eq(1).all().all()
assert len(frame) == 321 and frame.Tilenumber.nunique() == 20
environment = ["Exclusion", "Microhabitat"]
strata = ["Cohort", *environment]
models = {"environment": environment, "age_and_environment": strata}

# Same 15 census days in both start-age groups. Curves are relative to field entry.
# Percentages are weighted by recruits within a stratum; fold metrics are also
# reported giving each tile equal weight so that dense tiles do not dominate.
predictions = []
for tile, test in frame.groupby("Tilenumber"):
    train = frame.loc[frame.Tilenumber != tile]
    for model, keys in models.items():
        estimates = train.groupby(keys)[visits].mean()
        for key, group in test.groupby(keys):
            curve = estimates.loc[key].to_numpy()
            observed = group[visits].mean().to_numpy()
            for day, obs, pred in zip(days, observed, curve):
                predictions.append(dict(tile=tile, model=model, cohort=group.Cohort.iloc[0],
                                        treatment=group.Exclusion.iloc[0], habitat=group.Microhabitat.iloc[0],
                                        n=len(group), day=day, observed=obs, predicted=pred,
                                        brier=obs*(1-pred)**2+(1-obs)*pred**2))
results = pd.DataFrame(predictions)
results.to_csv(ROOT / "heldout_curves.csv", index=False)
totals = (results.assign(alive=lambda d:d.n*d.observed, expected=lambda d:d.n*d.predicted,
                         loss=lambda d:d.n*d.brier)
          .groupby(["model","tile","day"])[["n","alive","expected","loss"]].sum().reset_index())
totals["risk_error"] = abs(totals.alive - totals.expected) / totals.n
totals["brier"] = totals.loss / totals.n
metrics = []
for (model,tile), group in totals.groupby(["model","tile"]):
    group = group.sort_values("day")
    values = {}
    for field in ["risk_error","brier"]:
        y = group[field].to_numpy()
        values[field] = np.sum(np.diff(days)*(y[:-1]+y[1:])/2) / days[-1]
    metrics.append(dict(model=model,tile=tile,n=int(group.n.iloc[0]),**values))
folds = pd.DataFrame(metrics)
folds.to_csv(ROOT / "tile_scores.csv", index=False)
print("Mean over tiles\n",folds.groupby("model")[["brier","risk_error"]].mean())
paired = folds.pivot(index="tile",columns="model",values="brier")
print("Number of tiles with Brier improvement:",sum(paired.age_and_environment<paired.environment))
for end in [35, 84, 167, 338]:
    scores = []
    for (model, tile), group in totals.loc[totals.day <= end].groupby(["model","tile"]):
        group = group.sort_values("day")
        y = group.brier.to_numpy()
        scores.append((model, np.sum(np.diff(group.day)*(y[:-1]+y[1:])/2)/end))
    print("Brier to day", end, pd.DataFrame(scores, columns=["model","score"])
          .groupby("model").score.mean().to_dict())

counts = frame.groupby(strata)[visits].sum()
counts.columns = days.tolist()
counts.to_csv(ROOT / "numbers_alive.csv")
print("Numbers alive\n",counts[[0,35,84,338]].to_string())

# Sampling-compatible decompositions for a fixed risk q in one-polyp colonies.
# Here the marker (M) denotes the scored skeletal condition, not cause of death.
for treatment, missing, intact in [("open",.28,.28),("cage",.05,.47)]:
    conditional = intact / (1-missing)
    print(treatment,"P(M)", missing, "P(dead|no M)",round(conditional,4),
          "reconstructed survival",round((1-missing)*(1-conditional),4))
