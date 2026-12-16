"""Reproduce the three-interval test. Run with Python, pandas and NumPy.

Inputs beside this file: Figshare 23808870.v1, data.csv, file ID 41774313;
NOAA Climate at a Glance, county series MN-041 and MN-051, pcp/12/9/2007-2016.
The third observation is used only for evaluation and environmental diagnostics.
"""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parent
source = ROOT / "data.csv"
assert hashlib.md5(source.read_bytes()).hexdigest() == "f2d7ac23dc459e0ceabbbbec4c90bb58"
raw = pd.read_csv(source)
raw["age"] = raw.year - raw.slingYr
assert not raw.duplicated(["slingCd", "year"]).any()
assert raw.groupby("slingCd")[["site", "slingYr"]].nunique().eq(1).all().all()
assert set(raw.newLD.unique()) == {0, 1}
hist = raw.pivot(index=["site", "slingYr", "slingCd"], columns="age", values="newLD")
assert hist.loc[:, [0, 1, 2, 3]].notna().all().all()
assert not hist.diff(axis=1).gt(0).any().any()
fixed = hist.loc[hist[0].eq(1), [0, 1, 2, 3]].reset_index()
sites = sorted(raw.site.unique())


def forecast(n0, n1, n2):
    s1, s2 = n1/n0, n2/n0
    if s2 < s1*s1:
        return np.nan, np.nan
    if s1 in (0, 1):
        return s1, s1
    return s2*s2/s1, s2 - (s1-s2)**2/(1-s1)


cohorts = []
constraints = []
influences = []
active_sites = []
for year, group in fixed.groupby("slingYr"):
    counts = group.groupby("site")[[0, 1, 2, 3]].sum().reindex(sites, fill_value=0)
    n0, n1, n2, n3 = counts.sum().to_numpy()
    lo, hi = forecast(n0, n1, n2)
    s1, s2, s3 = np.array([n1, n2, n3])/n0
    cohorts.append(dict(cohort=year, n0=n0, n1=n1, n2=n2, n3=n3,
                        q0=1-n1/n0, q1=1-n2/n1, q2=1-n3/n2,
                        lower=lo, upper=hi, observed=s3))
    # All three polynomial moment margins must be nonnegative. They remain
    # defined even when the empirical first two intervals are incompatible.
    margins = [s2-s1*s1, s1*s3-s2*s2, (1-s1)*(s2-s3)-(s1-s2)**2]
    gradients = np.array([[-2*s1, 1, 0], [s3, -2*s2, s1],
                          [-(s2-s3)-2*(s1-s2), (1-s1)+2*(s1-s2), -(1-s1)]])
    cluster_influence = (counts[[1, 2, 3]].to_numpy()
                         - counts[[0]].to_numpy()*np.array([s1,s2,s3]))/n0
    influences.extend((cluster_influence @ gradients.T).T)
    active_sites.extend([counts[0].gt(0).sum()] * 3)
    constraints.extend((year, name, margin) for name, margin
                       in zip(["first_two", "lower", "upper"], margins))

result = pd.DataFrame(cohorts)
result.to_csv(ROOT/"cohorts.csv", index=False)
print(result.round(4).to_string(index=False))

# Approximate two-sided simultaneous intervals for all 7 x 3 margins,
# site-cluster multiplier procedure. All 2^14 sign patterns, joint across cohorts.
influence = np.array(influences)
cluster_count = np.asarray(active_sites)
se = np.sqrt((influence**2).sum(axis=1) * cluster_count/(cluster_count-1))
signs = np.array(list(itertools.product([-1, 1], repeat=len(sites))))
noise = (signs @ influence.T) / np.sqrt((influence**2).sum(axis=1))
critical = np.quantile(np.abs(noise).max(axis=1), .95, method="higher")
c = pd.DataFrame(constraints, columns=["cohort", "constraint", "margin"])
c["se_site"] = se
c["lower_sim"], c["upper_sim"] = c.margin-critical*se, c.margin+critical*se
c.to_csv(ROOT/"uncertainty.csv", index=False)
print("Critical value", round(critical,3), "clearly violated constraints:",
      c.loc[c.upper_sim < 0, ["cohort","constraint"]].to_dict("records"))

# Compare three ages at identical sites during identical autumn-to-autumn
# intervals. Each eligible site-year contributes the same weight at all ages.
pieces = []
for k in range(3):
    live = fixed.loc[fixed[k].eq(1), ["site", "slingYr", k+1]].copy()
    live["end_year"] = live.slingYr + k + 1
    live["age_step"] = k + 1
    live["dead"] = 1-live[k+1]
    pieces.append(live[["site","end_year","age_step","dead"]])
trans = pd.concat(pieces, ignore_index=True)
cells = trans.groupby(["site","end_year","age_step"]).dead.agg(["sum","size"])
cells.to_csv(ROOT/"site_year_age.csv")
d = cells["sum"].unstack()
n = cells["size"].unstack().dropna()
rate = d.loc[n.index]/n
w = 3/(1/n).sum(axis=1)
adjusted = rate.mul(w,axis=0).sum()/w.sum()
print("Matched site-years",len(w),"sites",len(set(w.index.get_level_values("site"))),
      "years",sorted(set(w.index.get_level_values("end_year"))),
      "standardized risks",adjusted.round(4).tolist())
# Effects of individual sites on the descriptive standardized contrast.
leave = []
for site in n.index.get_level_values("site").unique():
    v = w.loc[w.index.get_level_values("site") != site]
    leave.append(rate.loc[v.index].mul(v,axis=0).sum()/v.sum())
print("Leave-one-site ranges",pd.DataFrame(leave).agg(["min","max"]).round(4).to_dict())
pd.DataFrame({"age_step":adjusted.index,"risk":adjusted.values}).to_csv(ROOT/"matched.csv",index=False)
delta = adjusted.loc[3] - adjusted.loc[1]
site_deltas = np.array([r.loc[3]-r.loc[1] for r in leave])
n_sites = len(site_deltas)
se_delta = np.sqrt((n_sites-1)/n_sites * ((site_deltas-site_deltas.mean())**2).sum())
print("Matched third minus first risk (estimate, approximate site-jackknife 95% interval)",
      delta, delta+np.array([-1,1])*student_t.ppf(.975,n_sites-1)*se_delta)

# Independent weather measurement; rainfall does not enter the survival forecast.
weather = pd.DataFrame({county: {int(k[:4]): 25.4*float(row["value"])
                                  for k,row in json.loads((ROOT/f"precip_{county}.json")
                                                         .read_text())["data"].items()}
                        for county in ["douglas", "grant"]})
weather.index.name = "september_end_year"
weather.round(1).to_csv(ROOT/"weather_mm.csv")
print(weather.round().astype(int).to_string())
