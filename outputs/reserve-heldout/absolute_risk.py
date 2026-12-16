"""Absolute annual all-cause risk on the existing held-out groups.

Discrepancies compare probability intervals with held-out *sample* frequencies.
Intervals allow incomplete follow-up and unobserved survivor states. They do
not include estimation error, sampling variation or transport error.
"""
import hashlib
from itertools import product
import numpy as np
import pandas as pd
from check import INPUTS, OUT, fit, mice, plants


def model_risks(p, kernel):
    base = p @ kernel
    mass = base[:-3]
    death = base[-2]
    possible_survival = 1 - death
    year_one = (death, death + base[-1])
    if possible_survival < 1e-12:
        return year_one, (np.nan, np.nan)
    low = kernel[:, -2]
    high = low + kernel[:, -1]
    # Assign unresolved observations to surviving destinations at the extreme
    # next-year risk. Removing them from the survivor pool moves its average
    # away from that extreme. Reuse of one kernel may further narrow bounds.
    lo = low.min() + mass @ (low - low.min()) / possible_survival
    hi = high.max() + mass @ (high - high.max()) / possible_survival
    return year_one, (lo, hi)


def sample_risks(masks):
    counts = np.bincount(masks, minlength=8)
    n = len(masks)
    first_min = counts[1]
    first_max = counts[[1, 3, 5, 7]].sum()
    second_max = counts[[2, 3, 6, 7]].sum()
    possible = []
    for first in range(first_min, min(first_max, n - 1) + 1):
        extra = first - first_min
        low = counts[2] + max(0, counts[3] - extra)
        high = second_max - max(0, extra - counts[5])
        possible.extend([low / (n - first), high / (n - first)])
    second = (min(possible), max(possible)) if possible else (np.nan, np.nan)
    return (first_min / n, first_max / n), second


def score_group(kind, group, period, val, train, states):
    assert set(val.id).isdisjoint(train.id)
    p = np.bincount(val.s, minlength=states) / len(val)
    pred = model_risks(p, fit(train, states))
    obs = sample_risks(val["mask"].to_numpy())
    for year, ((pl, ph), (ol, oh)) in enumerate(zip(pred, obs), 1):
        assert np.isnan(pl) or -1e-10 <= pl <= ph + 1e-10 <= 1 + 1e-9
        close = far = np.nan
        if np.isfinite(pl + ol):
            close = max(0, ol - ph, pl - oh)
            far = max(abs(ph - ol), abs(oh - pl))
        yield dict(kind=kind, group=group, start=period, year=year, n_baseline=len(val),
                   train_rows=len(train), pred_low=pl, pred_high=ph, obs_low=ol, obs_high=oh,
                   error_min=close, error_max=far)


def verify():
    for masks in product(range(1, 8), repeat=3):
        options = [[v for v in (1, 2, 4) if v & m] for m in masks]
        all_fates = list(product(*options))
        first = [x.count(1)/3 for x in all_fates]
        second = [x.count(2)/(3-x.count(1)) for x in all_fates if x.count(1)<3]
        expected = [(min(first), max(first)), (min(second), max(second)) if second else (np.nan,np.nan)]
        assert np.allclose(sample_risks(masks), expected, equal_nan=True)
    rng = np.random.default_rng(814)
    for _ in range(500):
        p = rng.dirichlet(np.ones(3))
        k = rng.dirichlet(np.ones(6), size=3)
        any_fate = rng.dirichlet(np.ones(4), size=3)
        any_live = rng.dirichlet(np.ones(3), size=3)
        u = k[:, :3] + any_fate[:, :3]*k[:, -1,None] + any_live*k[:, -3,None]
        d = k[:, -2] + any_fate[:, -1]*k[:, -1]
        assert np.allclose(u.sum(1)+d,1)
        risks = (p@d, p@u@d/(p@u).sum())
        for risk, (lo,hi) in zip(risks,model_risks(p,k)):
            assert lo-1e-12 <= risk <= hi+1e-12
        full = np.column_stack((u, np.zeros(3), d, np.zeros(3)))
        assert np.allclose(model_risks(p,full),[[q,q] for q in risks])


def main():
    verify()
    for path, digest in INPUTS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest
    plant = plants()
    mouse, _ = mice()
    rows = []
    for year, frame in plant.groupby("year"):
        train = frame[frame.arm=="T"]
        for g in ("flower", "recruit"):
            val = frame[(frame.arm=="V") & (frame.groups==g)]
            if len(val):
                rows.extend(score_group("plant",g,year,val,train,3))
    for g, frame in mouse.groupby("env"):
        val = frame[frame.arm=="V"]
        if len(val):
            rows.extend(score_group("mouse",g,"first_exam",val,frame[frame.arm=="T"],2))
    results = pd.DataFrame(rows)
    old = pd.read_csv(OUT/"results.csv").query("model=='stationary'")
    first = results[results.year==1].copy()
    first["start"] = first.start.astype(str)
    joined = first.merge(old, on=["kind","group","start"],validate="one_to_one")
    assert len(joined)==len(old)==len(first)
    assert np.allclose(joined[["pred_low","pred_high"]], joined[["q1_pred_lo","q1_pred_hi"]])
    results.to_csv(OUT/"absolute-risks.csv", index=False)
    for tol in (0.02,0.05,0.10):
        out = results.assign(within=results.error_max.le(tol+1e-12),
                             outside=results.error_min.gt(tol+1e-12),
                             undefined=results.obs_low.isna() | results.pred_low.isna())
        print(tol,out.groupby(["kind","year"]).agg(total=("group","size"),within=("within","sum"),
              outside=("outside","sum"),undefined=("undefined","sum")).to_string())


if __name__=="__main__":
    main()
