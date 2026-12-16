"""Reproduce the two comparator checks and count usable cases at each horizon."""
from pathlib import Path

import numpy as np
import pandas as pd

import rank

out = Path(__file__).resolve().parent
v, items = rank.data()
time = v.time.to_numpy()
event = v.event.to_numpy()
fi = v[items].mean(axis=1).to_numpy()[:, None]
old = pd.read_csv(out / "cv_predictions.csv").query('model == "two"').set_index("id")
rows = []
for name in sorted(v.data_type.unique()):
    test = v.data_type.eq(name).to_numpy()
    train = ~test
    x, context = rank.design(v, items, train)
    held_time = time[test]
    held_event = event[test]
    observed = (held_event == 1) | (held_time > 0)
    row = dict(cohort=name, n=int(test.sum()), events=int(held_event.sum()))
    for label, inputs in [("direct", x), ("fi", rank.standard(fi, train))]:
        design = np.column_stack([context, inputs])
        pars = rank.aft(design[train], time[train], event[train], .1)
        mu = pars[0] + design[test] @ pars[1:-1]
        log_time = np.log(np.maximum(.5, held_time) / 365.)
        loss = rank.aft_loss(log_time, held_event, mu, pars[-1])
        row["C_"+label] = rank.concordance(held_time, held_event, mu)
        row["NLL_"+label] = loss[observed].mean()
        if label == "direct":
            prev = old.loc[v.id[test], "log_years"].to_numpy()
            row["max_logtime_discrepancy"] = np.max(np.abs(mu - prev))
    for h in [30, 90, 180, 365]:
        deaths = (held_event == 1) & (held_time <= h)
        known_living = (held_time > h) | ((held_event == 0) & (held_time == h))
        row[f"cases_{h}"] = int(deaths.sum())
        row[f"controls_{h}"] = int(known_living.sum())
        row[f"unknown_{h}"] = int(test.sum() - deaths.sum() - known_living.sum())
    rows.append(row)
d = pd.DataFrame(rows)
d.to_csv(out / "audit_controls.csv", index=False, float_format="%.9g")
print(d[["C_direct", "C_fi", "NLL_direct", "NLL_fi"]].mean().to_string())
print("maximum absolute difference, direct vs reparameterized log-time prediction:",
      d.max_logtime_discrepancy.max())
for h in [30, 90, 180, 365]:
    print(h, int(d[f"cases_{h}"].sum()), int((d[f"cases_{h}"]>0).sum()),
          int(d[f"controls_{h}"].sum()), int(d[f"unknown_{h}"].sum()))
