"""Reproduce the fixed, retrospective comparison using only archived inputs."""
import hashlib
import json
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import binomtest, fisher_exact, hypergeom


OUT = Path(__file__).resolve().parent
OLD = OUT.parent / "graded-heat-barrier"
KEY = ["temp", "sex", "lvl"]


def binomial_interval(success, total):
    interval = binomtest(int(success), int(total)).proportion_ci(method="exact")
    return float(interval.low), float(interval.high)


def load_split():
    flies = pd.read_csv(OLD / "raw/all_data_long_R3.csv")
    assert flies.id.is_unique and flies.dead.isin([0, 1]).all() and (flies.time > 0).all()
    flies["documented"] = flies.t_coma.notna() & flies.t_coma.le(flies.time)
    flies["rank_key"] = flies.id.map(
        lambda value: hashlib.sha256(("heat-closure-v1|" + value).encode()).hexdigest()
    )
    flies["pilot"] = ~flies.sort_values("rank_key").duplicated(KEY).reindex(flies.index)
    assert (flies.groupby(KEY).pilot.sum() == 1).all()
    return flies


def group_results(cells, r, r_lo, r_hi):
    out = []
    for label, frame in [("all", cells), *cells.groupby("temp")]:
        p = frame.p.mean()
        observed = frame.obs.mean()
        k = len(frame)
        # Two-sided independent bounded-outcome inequality with fixed cell weights.
        delta = np.sqrt(np.log(40) / 2 * (1 / frame.n).sum() / k**2)
        lower = p * (1-r_hi)
        upper = p * (1-r_lo)
        out.append(dict(group=label, cells=k, flies=int(frame.n.sum()), deaths=int(frame.deaths.sum()),
                        raw_death=frame.deaths.sum()/frame.n.sum(), observed=observed,
                        obs_lo=max(0, observed-delta), obs_hi=min(1, observed+delta),
                        before_lo=0.0, before_hi=p, after_lo=lower, after_hi=upper,
                        width_before=p, width_after=upper-lower,
                        shrinkage=p-(upper-lower), pred_A=p, pred_B=p*(1-r),
                        mae_A=(frame.p-frame.obs).abs().mean(),
                        mae_B=(frame.p*(1-r)-frame.obs).abs().mean(),
                        observed_inside=lower <= observed <= upper,
                        unresolved_bypass_lo=lower, unresolved_bypass_hi=upper+(1-p)))
    return pd.DataFrame(out)


def donor_sample():
    with zipfile.ZipFile(OLD / "raw/Thermal_repair_ALLDATA.xlsx") as archive:
        strings = ["".join(el.itertext()) for el in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        rows = []
        for row in sheet.findall(".//{*}row"):
            vals = []
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    vals.append(strings[int(value)] if cell.get("t") == "s" else value)
            if vals:
                rows.append(vals)
    frame = pd.DataFrame(rows[1:], columns=rows[0])
    frame["T"] = pd.to_numeric(frame.exp_temp_C)
    frame["log_min"] = np.log(60*pd.to_numeric(frame.t_coma_h))
    assert len(frame) == 120
    return frame


def donor_sensitivity(cells, r_lo, r_hi, draws=3000):
    sample = donor_sample()
    rng = np.random.default_rng(20261216)
    means = np.zeros(draws)
    for sex, d in sample.groupby("sex"):
        d = d.sort_values("T")
        x = np.column_stack((np.ones(len(d)), d["T"].to_numpy()-36))
        observed = d.log_min.to_numpy()
        draws_y = np.column_stack([rng.choice(g.log_min.to_numpy(), size=(draws,len(g)),replace=True)
                                   for _,g in d.groupby("T")])
        target = cells.loc[cells.sex == sex]
        design = np.column_stack((np.ones(len(target)), target.temp.to_numpy()-36))
        def probabilities(y):
            coefficients = y @ np.linalg.pinv(x).T
            sigma = np.sqrt(((y-coefficients@x.T)**2).sum(axis=1)/(len(d)-2))
            return ndtr((np.log(target.time.to_numpy())-coefficients@design.T)/sigma[:,None])
        assert np.allclose(probabilities(observed[None,:])[0],target.p.to_numpy(),atol=1e-12)
        means += probabilities(draws_y).sum(axis=1)/len(cells)
    p_lo, p_hi = np.quantile(means,[.025,.975])
    return dict(resamples=draws, mean_p_low=p_lo, mean_p_high=p_hi,
                sensitivity_envelope=[p_lo*(1-r_hi),p_hi*(1-r_lo)])


def stratified_dose_check(known):
    # Exact null distribution for the total low-dose survivors, conditioning
    # on the margins separately in each temperature/sex stratum.
    distribution = np.ones(1)
    observed = 0
    rows = []
    for (temp,sex), frame in known.groupby(["temp","sex"]):
        low = frame[frame.dose_bin == "low"]
        high = frame[frame.dose_bin == "high"]
        low_alive = int(low.dead.eq(0).sum())
        high_alive = int(high.dead.eq(0).sum())
        n_low, n_high = len(low), len(high)
        probabilities = hypergeom.pmf(np.arange(n_low+1),len(frame),low_alive+high_alive,n_low)
        distribution = np.convolve(distribution,probabilities)
        observed += low_alive
        rows.append(dict(temp=temp,sex=sex,low_n=n_low,low_alive=low_alive,high_n=n_high,
                         high_alive=high_alive))
    assert np.isclose(distribution.sum(),1.) and observed < len(distribution)
    p_two = min(1.,2*min(distribution[:observed+1].sum(),distribution[observed:].sum()))
    return pd.DataFrame(rows),float(p_two)


def main():
    flies = load_split()
    pilot = flies[flies.pilot]
    verified = pilot[pilot.documented]
    success = int(verified.dead.eq(0).sum())
    r = success/len(verified)
    r_lo, r_hi = binomial_interval(success,len(verified))
    hold = flies[~flies.pilot]
    hold_cells = hold.groupby(KEY,as_index=False).agg(n=("id","size"), deaths=("dead","sum"))
    predictions = pd.read_csv(OLD / "predictions.csv", usecols=[*KEY,"p","time"])
    cells = hold_cells.merge(predictions,on=KEY,how="left",validate="one_to_one")
    assert cells.p.notna().all() and ((cells.p >= 0) & (cells.p <= 1)).all()
    assert len(cells) == 94 and len(predictions) == 98
    cells["obs"] = cells.deaths / cells.n
    cells["before_lo"],cells["before_hi"] = 0.,cells.p
    cells["after_lo"],cells["after_hi"] = cells.p*(1-r_hi),cells.p*(1-r_lo)
    cells["pred_B"] = cells.p*(1-r)
    summary = group_results(cells, r, r_lo, r_hi)
    known = hold[hold.documented].copy()
    known["dose_bin"] = np.where(known.lvl<=100,"low","high")
    recovery = known.groupby("dose_bin").dead.agg(["size","sum"]).rename(columns={"size":"n","sum":"dead"})
    recovery["alive"] = recovery.n-recovery.dead
    recovery["fraction_alive"] = recovery.alive/recovery.n
    recovery["ci95_lo"],recovery["ci95_hi"] = zip(*[binomial_interval(x.alive,x.n) for x in recovery.itertuples()])
    odds = fisher_exact(recovery.loc[["low","high"],["alive","dead"]].to_numpy())
    strata, p_strata = stratified_dose_check(known)
    field = pd.read_csv(OLD/"field_summary.csv").query("period == 'Night'").copy()
    field["reported_dead_approx"] = field.sex.map({"M":.70,"F":.55})
    field["max_thermal_death_if_coma_required"] = field.failure
    report = dict(pilot_total=len(pilot),pilot_documented=len(verified),pilot_alive_after_coma=success,
                  r=r,r_interval=[r_lo,r_hi],heldout=len(hold),heldout_documented=len(known),
                  all_flies=len(flies),recorded_within=int(flies.documented.sum()),
                  heldout_missing_time=int(hold.t_coma.isna().sum()),
                  heldout_time_exceeds=int((hold.t_coma>hold.time).sum()),
                  nominal_fisher_p=float(odds.pvalue),
                  secondary_exact_dose_p_conditional_on_temp_and_sex=p_strata,
                  donor=donor_sensitivity(cells,r_lo,r_hi))
    cells.to_csv(OUT/"cells.csv",index=False)
    summary.to_csv(OUT/"summary.csv",index=False)
    recovery.to_csv(OUT/"recovery_by_dose.csv")
    strata.to_csv(OUT/"dose_by_temperature_and_sex.csv",index=False)
    field.to_csv(OUT/"night.csv",index=False)
    flies[["id",*KEY,"pilot"]].to_csv(OUT/"split.csv",index=False)
    (OUT/"result.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps(report,indent=2))
    print(summary.round(4).to_string(index=False))
    print(recovery.round(4).to_string())


if __name__ == "__main__":
    main()
