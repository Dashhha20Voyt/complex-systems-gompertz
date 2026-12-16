"""Reproduce the two-year reliability test. See protocol.txt for the estimand."""
import hashlib
import io
import json
import sys
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT / "work/g7src"
sys.path.extend(str(f) for f in DATA.glob("*.whl"))
import rdata

PLANT = ROOT / "work/aq_census_original.rda"
MOUSE = DATA / "mouse12b.zip"
INPUTS = {
    PLANT: "9d81a4e9a8b758860ce4245da5eae2c3b468ba92ed522ba4d9abc7ab58793853",
    MOUSE: "de7e7b5f5d161b58b8b22d1c6b500fda1728f526b10ed2fe204d27e4580d68e8",
}

# Each mask records the compatible outcomes: 1=death in year one,
# 2=death in year two, 4=survival to the end of year two.
def interval_mask(last_alive, first_dead, t1, t2):
    a = last_alive < t1
    b = last_alive < t2 and first_dead > t1
    c = first_dead > t2
    return int(a) + 2 * int(b) + 4 * int(c)


def plants():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        frame = rdata.read_rda(PLANT)["aq.census"].copy()
    assert not frame.duplicated(["plot", "plant", "year"]).any()
    training = set(sorted(frame["plot"].unique())[::2])
    maxyear = frame.year.max()
    records = []
    for (site, ident), h in frame.groupby(["plot", "plant"]):
        h = h.sort_values("year")
        status = dict(zip(h.year.astype(int), h.status))
        alive = {y:s for y,s in status.items() if s != "dead"}
        if not alive:
            continue
        last = max(alive)
        death = min((y for y,s in status.items() if s == "dead"), default=np.inf)
        assert last < death
        def state(y):
            s = alive.get(y)
            if s is None:
                return -1
            return 0 if s.startswith("recruit") else (2 if s == "flower" else 1)
        first = {s:min((y for y in alive if state(y)==i), default=None)
                 for i,s in [(0,"recruit"),(2,"flower")]}
        for y in alive:
            if y >= maxyear:
                continue
            groups = [s for s,start in first.items() if start==y and y+2<=maxyear]
            records.append(dict(site=int(site), id=f"{site}/{ident}", arm="T" if site in training else "V",
                                year=y, s=state(y), dest=state(y+1),
                                mask=interval_mask(last,death,y+1,y+2), groups=",".join(groups)))
    return pd.DataFrame(records)


def mice():
    with zipfile.ZipFile(MOUSE) as z:
        key = next(x for x in z.namelist() if x.endswith("RData"))
        df = rdata.read_rda(io.BytesIO(z.read(key)))["merged_dat"].copy()
    traits = ["Gait_disorders", "Forelimb_grip_strength"]
    df["s"] = (df[traits].max(axis=1)>0).astype(int).where(df[traits].notna().all(axis=1), -1)
    records = []
    audit = dict(total=0, baseline_missing=0, conflicting_death=0, demographic_missing=0)
    for (cohort, ident), h in df.groupby(["data_type","Mouse.ID"], observed=True):
        audit["total"] += 1
        h = h.sort_values("age_assess")
        assert h.age_assess.is_unique and h.age_death.nunique()<=1
        cs = ["facility","strain","diet","sex"]
        if h[cs].isna().any().any():
            audit["demographic_missing"] += 1
            continue
        assert (h[cs].nunique()==1).all()
        start = h.iloc[0]
        if start.s < 0:
            audit["baseline_missing"] += 1
            continue
        t1 = start.age_assess + 365
        t2 = t1 + 365
        last = h.age_assess.max()
        death = h.age_death.max()
        if np.isfinite(death) and death < last:
            audit["conflicting_death"] += 1
            death = np.nan
        if np.isfinite(death):
            mask = 1 if death<=t1 else (2 if death<=t2 else 4)
        else:
            mask = interval_mask(last,np.inf,t1,t2)
        exam = h.loc[h.s.ge(0) & h.age_assess.sub(t1).abs().le(30)].copy()
        dest = -1
        if not mask & 1 and len(exam):
            dest = int(exam.loc[(exam.age_assess-t1).abs().idxmin(),"s"])
        uid = f"{cohort}/{ident}"
        records.append(dict(id=uid, env="/".join([str(cohort)]+list(map(str,start[cs]))),
                            age=start.age_assess, s=int(start.s),dest=dest,mask=mask,
                            rank=hashlib.sha256(("reserve-test-1|"+uid).encode()).hexdigest()))
    frame = pd.DataFrame(records).sort_values(["env","rank"])
    frame["arm"] = np.where(frame.groupby("env").cumcount()%2==0,"T","V")
    return frame, audit


def fit(frame, nstates):
    # Columns: measured destinations, survived with unknown destination, dead, unknown vital status.
    counts = np.zeros((nstates,nstates+3), dtype=int)
    for r in frame.itertuples():
        if r.mask == 1:
            j = nstates+1
        elif r.mask & 1:
            j = nstates+2
        else:
            j = r.dest if r.dest>=0 else nstates
        counts[r.s,j] += 1
    weights = counts.astype(float)
    weights[weights.sum(1)==0,-1] = 1
    weights /= weights.sum(1)[:,None]
    return weights


def classify(lo, hi, eps=.01):
    if not np.isfinite(lo+hi):
        return "?"
    if lo > eps:
        return "+"
    if hi < -eps:
        return "-"
    if lo>=-eps and hi<=eps:
        return "0"
    return "?"


def forecast(p, K, H):
    # Conditional on p, all bounds allow arbitrary assignments of unresolved records.
    base = p@K
    death = base[-2]
    unknown = base[-1]
    next_low = H[:,-2]
    next_high = H[:,-2]+H[:,-1]
    if death>=1-1e-12:
        return np.nan,np.nan
    certain_alive = base[:-2].sum()
    def extremes(risks, g):
        # If y is the surviving fraction, Delta = g-1+y+C/y. Unknown live
        # destinations can all take the extreme risk g for the relevant bound.
        c = base[:-3]@(risks-g)
        ys = [certain_alive, 1-death]
        if c>0 and certain_alive < np.sqrt(c) < 1-death:
            ys.append(np.sqrt(c))
        assert abs(certain_alive+unknown+death-1)<1e-9
        return [g-1+y+(c/y if y>0 else 0) for y in ys]
    return max(-1,min(extremes(next_low,min(next_low)))),min(1,max(extremes(next_high,max(next_high))))


def cp(k,n,side):
    if n==0:
        return 0. if side=="lo" else 1.
    if side=="lo":
        return beta.ppf(.0125,k,n-k+1) if k else 0.
    return beta.ppf(.9875,k+1,n-k) if k<n else 1.


def observed(frame, ci=False):
    masks = frame["mask"].to_numpy()
    n = len(masks)
    if n==0:
        return np.nan,np.nan
    a,b = int((masks==1).sum()),int(((masks&1)!=0).sum())
    c,d = int((masks==2).sum()),int(((masks&2)!=0).sum())
    if a==n:
        return np.nan,np.nan
    # Widen rather than impose independence of follow-up and health.
    if ci:
        return cp(c,n-a,"lo")-cp(b,n,"hi"), cp(min(d,n-b),n-b,"hi")-cp(a,n,"lo")
    counts = np.bincount(masks,minlength=8)
    # Enumerate year-one deaths; they cannot also die in year two.
    vals = []
    for first in range(a,min(b,n-1)+1):
        assigned = first-a
        min_second = c+max(0,counts[3]-assigned)
        max_second = d-max(0,assigned-counts[5])
        assert 0<=min_second<=max_second<=n-first
        vals.extend([min_second/(n-first)-first/n,max_second/(n-first)-first/n])
    return min(vals),max(vals)


def addrows(rows, kind, key, period, val, t0, H, bench, nstates):
    if val.empty:
        return
    assert set(val.id).isdisjoint(t0.id)
    p = np.bincount(val.s,minlength=nstates)/len(val)
    K = fit(t0,nstates)
    obs = observed(val)
    obs_ci = observed(val,ci=True) if kind=="mouse" else (np.nan,np.nan)
    baseline = observed(bench)
    for model,(lo,hi) in {"stationary":forecast(p,K,K),"second_period":forecast(p,K,H),
                            "donor_only":baseline}.items():
        vals = dict(kind=kind,group=key,start=period,model=model,n=len(val),n_train=len(t0),
                    n_base=len(bench),p=json.dumps(p.tolist()),q1_pred_lo=float(p@K[:,-2]),
                    q1_pred_hi=float(p@(K[:,-2]+K[:,-1])), first_deaths=int((val["mask"]==1).sum()),
                    second_deaths=int((val["mask"]==2).sum()),through_two=int((val["mask"]==4).sum()),
                    unresolved=int((~val["mask"].isin([1,2,4])).sum()),
                    pred_lo=lo,pred_hi=hi,pred=classify(lo,hi),obs_lo=obs[0],obs_hi=obs[1],
                    obs=classify(*obs),obs_ci_lo=obs_ci[0],obs_ci_hi=obs_ci[1],
                    min_age=val.age.min() if kind=="mouse" else np.nan,
                    max_age=val.age.max() if kind=="mouse" else np.nan)
        rows.append(vals)


def plant_run(frame, skipped=None):
    if skipped is not None:
        frame = frame[frame.site!=skipped]
    rows = []
    for year,h in frame.groupby("year"):
        t0 = h[h.arm=="T"]
        H = fit(frame[(frame.year==year+1)&(frame.arm=="T")],3)
        for group in ["flower","recruit"]:
            g = h[h.groups==group]
            addrows(rows,"plant",group,year,g[g.arm=="V"],t0,H,g[g.arm=="T"],3)
    return rows


def main():
    for path, digest in INPUTS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest, path
    plant = plants()
    mouse,audit = mice()
    rows = plant_run(plant)
    for group,g in mouse.groupby("env"):
        tr = g[g.arm=="T"]
        s = tr[(tr["mask"]&1==0)&tr.dest.ge(0)].copy()
        s["s"] = s.dest
        s["dest"] = -1
        s["mask"] = s["mask"].map({2:1,4:4,6:7})
        assert s["mask"].notna().all()
        addrows(rows,"mouse",group,"first_exam",g[g.arm=="V"],tr,fit(s,2),tr,2)
    results = pd.DataFrame(rows)
    assert (results.pred_lo.dropna()<=results.pred_hi.dropna()+1e-12).all()
    assert (results.obs_lo.dropna()<=results.obs_hi.dropna()+1e-12).all()
    results.to_csv(OUT/"results.csv",index=False)
    omitted = [dict(omit=site,**r) for site in sorted(plant.site.unique())
               for r in plant_run(plant,skipped=site)]
    pd.DataFrame(omitted).to_csv(OUT/"plant-site-sensitivity.csv",index=False)
    counts = results.groupby(["kind","model","pred","obs"]).size().rename("n")
    counts.to_csv(OUT/"counts.csv")
    print(json.dumps(audit),counts.to_string(),sep="\n")


if __name__=="__main__":
    main()
