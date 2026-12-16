"""Pair-moment inversion and sharp moment bounds for surviving coral polyps.

BCO-DMO 659092 v1 & 659064 v1, CC BY 4.0, Lunden and Cordes.
Give every fragment equal weight before choosing one or two of its polyps.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.special import betaln


OUT = Path(__file__).resolve().parent


def moments(d):
    n = d.livePolypsNum_start.to_numpy()
    y = d.livePolypsNum_end.to_numpy()
    assert np.all((0 <= y) & (y <= n) & (n >= 2))
    a = (y/n).mean()
    b = (y*(y-1)/(n*(n-1))).mean()
    return a, b


def inversion(a, b):
    p = 1 - b/a if a > 0 else np.nan
    u = 1 - a*a/b if b > 0 else np.nan
    return p, u


def moment_bounds(n, a, b):
    k = np.arange(n+1, dtype=float)
    weights = np.vstack([np.ones(n+1), k/n, k*(k-1)/(n*(n-1))])
    e = np.zeros(n+1)
    e[0] = 1
    lo = linprog(e, A_eq=weights, b_eq=[1,a,b], bounds=(0,None), method="highs")
    hi = linprog(-e, A_eq=weights, b_eq=[1,a,b], bounds=(0,None), method="highs")
    if not lo.success or not hi.success:
        return np.nan, np.nan
    return lo.fun, -hi.fun


def beta_risk(n, a, b):
    if a in (0,1):
        return 1-a
    if abs(b-a*a) < 1e-12:
        return (1-a)**n
    if not a*a < b < a:
        return np.nan
    total = (a-b)/(b-a*a)
    alpha, beta = a*total, (1-a)*total
    return np.exp(betaln(alpha, beta+n)-betaln(alpha, beta))


def main():
    for file, digest in [("lophelia_temp.csv","e4639fcfac8f58df788975d9b7da8dd8"),
                         ("lophelia_oxygen.csv","626dd9f570f384cf267620016721a721")]:
        assert hashlib.md5((OUT/file).read_bytes()).hexdigest() == digest
    temp = pd.read_csv(OUT/"lophelia_temp.csv")
    assert not temp.duplicated(["temp_treatment","individual"]).any()
    assert np.allclose(100 * temp.livePolypsNum_end/temp.livePolypsNum_start,
                       temp.percent_survivorship, atol=.06)
    records, checks, distribution = [], [], []
    for t, d in temp.groupby("temp_treatment"):
        a,b = moments(d)
        p,u = inversion(a,b)
        eligible = d[d.livePolypsNum_start >= 3]
        a3,b3 = moments(eligible)
        n3,y3 = eligible.livePolypsNum_start, eligible.livePolypsNum_end
        c3 = (y3*(y3-1)*(y3-2)/(n3*(n3-1)*(n3-2))).mean()
        # The beta model predicts E[V^3] where V is a fragment's local
        # single-polyp survival probability. Evaluate on the same fragments.
        if a3 in (0, 1):
            beta_third = a3
        elif a3*a3 < b3 < a3:
            precision = (a3-b3)/(b3-a3*a3)
            beta_third = b3*(a3*precision+2)/(precision+2)
        else:
            beta_third = np.nan
        records.append(dict(temp=t, fragments=len(d), n=d.livePolypsNum_start.sum(),
                            y=d.livePolypsNum_end.sum(), zero=int(d.livePolypsNum_end.eq(0).sum()),
                            A=a,B=b, mean_loss=1-a, p=p, u=u, third_n=len(eligible), third=c3,
                            predicted_third=b3*b3/a3 if a3 > 0 else 0, beta_third=beta_third))
        for n in sorted(set(d.livePolypsNum_start) | {4}):
            low,high=moment_bounds(n,a,b)
            shock = u+(1-u)*p**n if 0<=u<=1 and 0<=p<=1 else np.nan
            distribution.append(dict(temp=t, n=n, lower=low, upper=high, shock=shock,
                                     beta=beta_risk(n,a,b), independent=(1-a)**n))
        # Published temperature table has no tank name. Identical pairs
        # of measured temperature and salinity define the held-out water group.
        water_groups = d.groupby(["temperature","salinity"])
        assert len(water_groups) == 3
        for (actual_t,sal), held in water_groups:
            train = d[~d.index.isin(held.index)]
            a0,b0 = moments(train)
            p0,u0 = inversion(a0,b0)
            n = held.livePolypsNum_start.to_numpy()
            y = held.livePolypsNum_end.eq(0).to_numpy(dtype=float)
            forecast = (u0+(1-u0)*p0**n if 0<=p0<=1 and 0<=u0<=1
                        else np.full(len(n),np.nan))
            zero_boundary = a0 == 0 and b0 == 0
            # Unique risk at A=0 even though p and u have no unique values.
            if zero_boundary:
                forecast = np.ones(len(n))
            checks.append(dict(temp=t, actual_temp=actual_t, salinity=sal, held=len(y),
                               zeros=int(y.sum()), local_p=p0, shock_u=u0,
                               risk=forecast.mean(), brier=((forecast-y)**2).mean(),
                               baseline_brier=((train.livePolypsNum_end.eq(0).mean()-y)**2).mean()))
    for name,rows in [("pair_moments",records),("pair_bounds",distribution),("pair_holdout",checks)]:
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False,float_format="%.10g")
    oxygen=pd.read_csv(OUT/"lophelia_oxygen.csv")
    assert not oxygen.duplicated(["DO_treatment","individual"]).any()
    oxygen.groupby("DO_treatment").percent_survivorship.agg(["count","min","max"]).to_csv(OUT/"oxygen_check.csv")
    assert np.allclose(inversion(.8*.75,.8*.75**2),[.25,.2])
    for n in (2,4,8):
        low, high = moment_bounds(n,.8*.75,.8*.75**2)
        for q in [.2+.8*.25**n,beta_risk(n,.8*.75,.8*.75**2)]:
            assert low-1e-8 <= q <= high+1e-8
    print(pd.DataFrame(records).round(4).to_string(index=False))
    print(pd.DataFrame(distribution).query("n == 4").round(4).to_string(index=False))
    print(pd.DataFrame(checks).groupby("temp").agg(
        valid=("risk","count"), u_min=("shock_u","min"),u_max=("shock_u","max"),
        brier=("brier","mean")).round(4).to_string())


if __name__ == "__main__":
    main()
