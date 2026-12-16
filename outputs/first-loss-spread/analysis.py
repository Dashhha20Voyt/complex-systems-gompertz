"""First observed partial loss in Acropora. Run python analysis.py [light.csv]."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT.parent/"coral-reserve-law"/"light.csv"
if not source.exists() and (OUT/"light.csv").exists():
    source = OUT/"light.csv"
data = pd.read_csv(source).query("dose == 124").copy()
key = ["expt", "tank", "disc", "ind"]
assert not data.duplicated(key + ["age"]).any()
assert data.groupby("tank").climate.nunique().max() == 1
env = data[["tank", "climate"]].drop_duplicates().sort_values("tank")
all_tanks = env.tank.to_numpy()
rng = np.random.default_rng(20261215)
draw_weights = np.zeros((10000, len(all_tanks)), dtype=int)
for climate, block in env.groupby("climate"):
    ix = np.flatnonzero(np.isin(all_tanks, block.tank))
    draw_weights[:, ix] = rng.multinomial(len(ix), np.full(len(ix), 1/len(ix)), len(draw_weights))


def intervals(strict):
    rows = []
    counts = dict(traces=0, baseline_invalid=0, flagged=0, included=0, missing_followup=0)
    for label, series in data.groupby(key):
        counts["traces"] += 1
        s = series.sort_values("age").set_index("age")
        if 1 not in s.index or s.at[1, "n"] < 1 or s.at[1, "alive"] != 1:
            counts["baseline_invalid"] += 1
            continue
        inconsistent = (s.alive.ne(s.n.gt(0).astype(int)).any() or (s.alive.diff() > 0).any())
        counts["flagged"] += int(inconsistent)
        if inconsistent and strict:
            continue
        counts["included"] += 1
        history = "none"
        for age in range(1, 3 if label[0] == 1 else 4):
            if age + 1 not in s.index:
                counts["missing_followup"] += 1
                break
            n = int(s.at[age, "n"])
            next_n = int(s.at[age+1, "n"])
            death = int(s.at[age+1, "alive"] == 0)
            if n < 1 or (not death and next_n < 1):
                break
            decline = not death and next_n < n
            rows.append(dict(zip(key, label)) | dict(age=age, climate=s.at[age, "climate"],
                n=n, prev_n=s.at[age-1, "n"] if age > 1 else np.nan, death=death,
                history=history, first_loss=int(decline and history == "none")))
            if death:
                break
            if history == "none" and decline:
                history = "new"
            elif history == "new":
                history = "past"
    return pd.DataFrame(rows), counts


def summary(frame, by):
    return frame.groupby(by, as_index=False).agg(
        at_risk=("death", "size"), deaths=("death", "sum"), first_losses=("first_loss", "sum"))


def clustered_ratio(by_tank, num, den):
    t = by_tank.groupby("tank")[[num, den]].sum().reindex(all_tanks, fill_value=0)
    numerator, denominator = draw_weights @ t[num].to_numpy(), draw_weights @ t[den].to_numpy()
    have = denominator > 0
    bounds = np.quantile(numerator[have]/denominator[have], [.025, .975]) if have.any() else [np.nan]*2
    return dict(estimate=t[num].sum()/t[den].sum() if t[den].sum() else np.nan,
                lo=bounds[0], hi=bounds[1], bootstrap_valid=int(have.sum()))


def matched(frame):
    strata = ["expt", "tank", "climate", "age", "n"]
    stats = frame.groupby(strata + ["history"]).death.agg(["size", "sum"]).unstack().fillna(0)
    stats = stats.reindex(columns=pd.MultiIndex.from_product([["size","sum"],["new","none"]]),fill_value=0)
    shared = stats.loc[(stats["size","new"] > 0) & (stats["size","none"] > 0)].copy()
    shared.columns = ["_".join(v) for v in shared.columns]
    shared = shared.reset_index()
    shared["weight"] = shared.size_new * shared.size_none / (shared.size_new + shared.size_none)
    shared["event_new"] = shared.weight * shared.sum_new / shared.size_new
    shared["event_none"] = shared.weight * shared.sum_none / shared.size_none
    shared["contrast"] = shared.event_new - shared.event_none
    return shared


def held_out(frame):
    f = frame.copy()
    f["size_bin"] = f.n.clip(upper=3)
    predictions = []
    for label, target in f.groupby(["expt","age","climate","tank"]):
        expt, age, climate, tank = label
        donors = f[(f.expt == expt) & (f.age == age) & (f.climate == climate) & (f.tank != tank)]
        if donors.empty:
            continue
        for (size_bin, history), subjects in target.groupby(["size_bin", "history"]):
            same = donors[donors.size_bin == size_bin]
            use = same if len(same) else donors
            base = (use.death.sum() + .5)/(len(use) + 1)
            both = same[same.history == history]
            part = subjects.copy()
            part["donors_bin"] = len(same)
            part["donors_bin_history"] = len(both)
            part["base"] = base
            for weight in (2, 5, 10):
                part[f"p{weight}"] = (both.death.sum() + weight*base)/(len(both) + weight)
            predictions.append(part)
    pred = pd.concat(predictions, ignore_index=True)
    assert len(pred) == len(f)
    return pred


notes = []
contrasts = []
scores = []
for strict, name in [(True, "primary"), (False, "first_death_absorbing")]:
    steps, counts = intervals(strict)
    notes.append({"analysis": name} | counts)
    incidence = steps[(steps.n >= 2) & (steps.history == "none")]
    landmark = steps[steps.age > 1]
    compare = landmark[landmark.history.isin(["none", "new"])]
    if strict:
        summary(incidence, ["age"]).to_csv(OUT/"incidence.csv", index=False)
        summary(incidence, ["expt","age","climate","tank"]).to_csv(OUT/"incidence_cells.csv", index=False)
        summary(landmark, ["age","history"]).to_csv(OUT/"followup.csv", index=False)
        summary(landmark, ["expt","age","climate","tank","history"]).to_csv(OUT/"followup_cells.csv", index=False)
    for restriction, sample in [("all",compare), ("previous_2plus", compare[compare.prev_n >= 2])]:
        cells = matched(sample)
        if strict and restriction == "all":
            cells.to_csv(OUT/"shared_cells.csv", index=False)
        for age in [0,2,3]:
            sub = cells if age == 0 else cells[cells.age == age]
            risks = {k: sub["event_"+k].sum()/sub.weight.sum() if sub.weight.sum() else np.nan for k in ["new","none"]}
            contrasts.append(dict(analysis=name, restriction=restriction, age=age, cells=len(sub),
                tanks=sub.tank.nunique(), n_new=sub.size_new.sum(), n_none=sub.size_none.sum(),
                deaths_new=sub.sum_new.sum(), deaths_none=sub.sum_none.sum(), **risks,
                **clustered_ratio(sub, "contrast", "weight")))
    pred = held_out(compare)
    for model in ["base","p2","p5","p10"]:
        pred["bs_"+model] = (pred[model]-pred.death)**2
    pred["difference"] = pred.bs_p5 - pred.bs_base
    pred["cases"] = 1
    if strict:
        pred.to_csv(OUT/"predictions.csv",index=False)
    for age in [0,2,3]:
        sub = pred if age == 0 else pred[pred.age == age]
        scores.append(dict(analysis=name, age=age, n=len(sub), tanks=sub.tank.nunique(),
            deaths=sub.death.sum(), empty_bin=(sub.donors_bin == 0).sum(),
            empty_history=(sub.donors_bin_history == 0).sum(),
            tank_average=sub.groupby("tank").difference.mean().mean(),
            **sub[["bs_base","bs_p2","bs_p5","bs_p10"]].mean().to_dict(),
            **clustered_ratio(sub, "difference", "cases")))
pd.DataFrame(notes).to_csv(OUT/"trace_audit.csv",index=False)
pd.DataFrame(contrasts).to_csv(OUT/"matched.csv",index=False)
pd.DataFrame(scores).to_csv(OUT/"scores.csv",index=False)
for name in ["trace_audit","incidence","followup","matched","scores"]:
    print(name, pd.read_csv(OUT/(name+".csv")).round(4).to_string(index=False), sep="\n")
