"""Bound undetected gut-barrier events in the intermediate Zanco cohort.

Run with pandas and scipy. Inputs are in work/barrier-misses-new and the
previously frozen Zanco count table. Source links are in the adjacent report.
"""
import csv
import hashlib
from pathlib import Path

import pandas as pd
from scipy.stats import beta, binom


OUT = Path(__file__).resolve().parent
INPUT = OUT.parents[1] / "work" / "barrier-misses-new"


def verify(path, expected):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path


def savola_counts():
    source = INPUT / "savola.csv"
    verify(source, "641bcf918a2c4e66f98c158cd356fe394ccebbe80071ed0368eba7f5a10ca272")
    fields = ["Vial", "Protein", "Date", "Dead", "Smurf"]
    raw = pd.read_csv(source)
    daily = raw.loc[raw.Treat.eq("Control"), fields].drop_duplicates()
    assert not daily.duplicated(["Vial", "Date"]).any()
    assert daily.Vial.nunique() == 200
    records = []
    for fly, visits in daily.groupby("Vial"):
        deaths = visits.loc[visits.Dead.eq(1), "Date"]
        if deaths.empty:
            continue
        assert len(deaths) == 1 and deaths.iloc[0] == visits.Date.max()
        positive = visits.loc[visits.Smurf.eq(1)]
        live = positive.loc[positive.Dead.eq(0) & positive.Date.lt(deaths.iloc[0])]
        records.append(dict(fly=fly, protein=visits.Protein.iloc[0], death=1,
                            ever=int(not positive.empty), live=int(not live.empty),
                            terminal_only=int(not positive.empty and live.empty),
                            even=int(live.Date.mod(2).eq(0).any()),
                            odd=int(live.Date.mod(2).eq(1).any())))
    per_fly = pd.DataFrame(records)
    columns = ["death", "ever", "live", "terminal_only", "even", "odd"]
    by_diet = per_fly.groupby("protein")[columns].sum()
    by_diet.loc["all"] = per_fly[columns].sum()
    by_diet.to_csv(OUT / "savola_by_protein.csv")
    print(by_diet)


def transferred_bounds():
    # Published counts from Yu et al., wild-type females, 0.06 g/L cholesterol.
    # These are separate comparisons in the same paper; do not pool.
    verify(INPUT / "yu_Supplemental Information.pdf",
           "628aaf67017ce2ed2a00f38e02803e7995439d5fa7b1bbcd33cae6157913f2be")
    tables = [("S8", 72, 99), ("S14", 74, 96)]
    previous = pd.read_csv(OUT.parent / "gut-event-coverage" / "summary.csv")
    row = previous[(previous.chol_g_l == 0.075) & (previous.days == 42)].iloc[0]
    n, deaths, seen = (int(row[key]) for key in ["at_risk", "deaths_lower", "signals"])
    assert (n, deaths, seen) == (53, 51, 21)
    alpha = 0.025  # one-sided error for each of the two bounds
    results = []
    for label, positive, total in tables:
        lower = beta.ppf(alpha, positive, total - positive + 1)
        for penalty in (0, 0.025, 0.05, 0.075, 0.10, 0.125):
            floor = lower - penalty
            upper = max(k for k in range(seen, n + 1)
                        if binom.cdf(seen, k, floor) >= alpha)
            results.append(dict(table=label, positive=positive, total=total,
                                penalty=penalty, sensitivity_floor=floor,
                                true_events_upper=upper, missed_upper=upper-seen,
                                deaths_without_event_lower=max(0, deaths-upper)))
        critical = beta.ppf(1-alpha, seen+1, deaths-seen)
        print(label, "lower donor bound", lower, "maximum penalty to exclude 30",
              lower-critical, "(strict inequality)")
    with (OUT / "transferred_bounds.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print("Independently known sensitivity, one-sided 5% cutoff:",
          beta.ppf(0.95, seen+1, deaths-seen))


if __name__ == "__main__":
    savola_counts()
    transferred_bounds()
