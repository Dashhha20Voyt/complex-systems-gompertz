"""Reproduce the head-to-head comparison of recovery and remaining survival."""
import hashlib
import io
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "state-audit"))
import audit

ITEMS = {"gait": "Gait_disorders", "grip": "Forelimb_grip_strength", "coat": "Coat_condition"}
GROUPS = list(ITEMS)
KEYS = audit.MKEY
HORIZONS = [180, 365, 540]


def save(name, table):
    pd.DataFrame(table).to_csv(OUT / name, index=False, float_format="%.9g")


def anchors():
    a, _ = audit.read_mice()
    import rdata
    with zipfile.ZipFile(audit.check.MICE / "mouse12b.zip") as archive:
        filename, = [name for name in archive.namelist() if name.endswith(".RData")]
        raw_bytes = archive.read(filename)
    original = rdata.read_rda(io.BytesIO(raw_bytes))["merged_dat"].copy()
    ids = original.data_type.astype(str) + "/" + original["Mouse.ID"].astype(str)
    last = original.groupby(ids).age_assess.transform("max")
    mortality_cohorts = set(original.loc[original.age_death.ge(last), "data_type"].astype(str))
    print("RData sha256:", hashlib.sha256(raw_bytes).hexdigest())
    items = list(ITEMS.values())
    panel = a[items]
    include = panel.notna().all(axis=1) & panel.sum(axis=1).eq(.5) & panel.eq(.5).any(axis=1)
    v = a.loc[include].copy()
    v["profile"] = panel.loc[include].idxmax(axis=1).map({k: p for p, k in ITEMS.items()})
    v["traced_study"] = v.data_type.isin(mortality_cohorts)
    return v


def overlap(v):
    nprofile = v.groupby(KEYS, observed=True).profile.transform("nunique")
    return v.loc[nprofile.eq(3)].copy()


def population(v, traced_only, first_only):
    d = overlap(v[v.traced_study] if traced_only else v)
    if first_only:
        d = overlap(d.sort_values(["age_assess","id"]).drop_duplicates("id"))
        assert d.id.is_unique
    d["stratum"] = d.groupby(KEYS, observed=True, sort=True).ngroup()+1
    sizes = d.groupby(["stratum","profile"]).size().unstack()
    units = sizes.min(axis=1)
    weights = units / units.sum()
    assert sizes.ge(1).all().all() and np.isclose(weights.sum(),1)
    d["stratum_weight"] = d.stratum.map(weights)
    d["weight"] = d.stratum_weight / d.groupby(["stratum","profile"]).id.transform("size")
    assert np.allclose(d.groupby("profile").weight.sum(),1)
    return d


def endpoints(d):
    d = d.copy()
    assert d.nominal.gt(0).all() and d["last"].ge(d.age_assess).all()
    date = d.death-d.age_assess
    assert date.dropna().ge(0).all()
    follow = d["last"]-d.age_assess
    nxt = d[["next_"+i for i in ITEMS.values()]].copy()
    nxt.columns = GROUPS
    index = np.arange(len(d))
    original_score = pd.Series(nxt.to_numpy()[index,[GROUPS.index(g) for g in d.profile]], index=d.index)
    timely = d.gap.sub(d.nominal).abs().le(7)
    live = d.death_sched.eq(0)
    dead = d.death_sched.eq(1)
    d["observed_gap"] = d.gap
    d["last_follow_days"] = follow
    d["death_days"] = date
    for label, good, determinate in [
        ("recovery", nxt.eq(0).all(axis=1), nxt.notna().all(axis=1)),
        ("original_sign", original_score.eq(0), original_score.notna())]:
        assessed = live & timely & determinate
        outcome = good.astype(float).where(assessed)
        outcome = outcome.mask(dead,0.)
        d[label+"_lo"] = outcome.fillna(0.)
        d[label+"_hi"] = outcome.fillna(1.)
    for h in HORIZONS:
        d[f"rmst{h}_lo"] = date.fillna(follow).clip(upper=h)
        d[f"rmst{h}_hi"] = date.fillna(h).clip(upper=h)
    return d.sort_values(["stratum","profile","id","age_assess"])


def summarize(d,label,independent):
    outcomes = {"recovery":1., **{f"rmst{h}":float(h) for h in HORIZONS},"original_sign":1.}
    profile_rows = []
    contrast_rows = []
    for outcome,span in outcomes.items():
        means = {}
        for group,v in d.groupby("profile",sort=False):
            low = v[outcome+"_lo"]; high = v[outcome+"_hi"]
            assert low.le(high).all() and low.ge(0).all() and high.le(span).all()
            known = np.isclose(low,high)
            lo,hi = v.weight.dot(low),v.weight.dot(high)
            cell_observed = v.assign(observed=low.where(known)).groupby("stratum")["observed"].mean()
            cell_weights = v.groupby("stratum").stratum_weight.first()
            obs = cell_weights.dot(cell_observed) if cell_observed.notna().all() else np.nan
            row = dict(population=label,profile=group,outcome=outcome,rows=len(v),mice=v.id.nunique(),
                       strata=v.stratum.nunique(),known=int(known.sum()),lower=lo,upper=hi,observed_mean=obs)
            if outcome in ["recovery","original_sign"]:
                row["observed_recovered"] = int(low.sum())
            else:
                row["death_by_horizon"] = int(v.death_days.le(span).sum())
            profile_rows.append(row)
            means[group]=(lo,hi,obs,v.weight.dot(v.weight))
        for g,b in combinations(GROUPS,2):
            l1,u1,o1,w1=means[g]; l0,u0,o0,w0=means[b]
            lower,upper=l1-u0,u1-l0
            row=dict(population=label,outcome=outcome,first=g,second=b,lower=lower,upper=upper,
                     observed_diff=o1-o0)
            if independent and outcome in ["recovery","rmst365"]:
                radius=span*np.sqrt(.5*(w1+w0)*np.log(12/.05))
                row.update(simultaneous_low=max(-span,lower-radius),simultaneous_high=min(span,upper+radius))
            contrast_rows.append(row)
    return profile_rows,contrast_rows


def omit_strata(d):
    rows = []
    for dropped in d.stratum.unique():
        v = d[d.stratum.ne(dropped)].copy()
        retained = v.drop_duplicates("stratum").stratum_weight.sum()
        if retained==0: continue
        v["stratum_weight"] /= retained
        v["weight"] /= retained
        _,diff = summarize(v, "without_stratum_"+str(dropped), independent=False)
        rows.extend(r for r in diff if r["outcome"] in ["recovery","rmst365"])
    return rows


def complete_strata(d):
    """Keep whole strata with complete recovery for every profile, then renormalize."""
    known=d.recovery_lo.eq(d.recovery_hi)
    keep=known.groupby(d.stratum).transform("all")
    v=d[keep].copy()
    retained=v.drop_duplicates("stratum").stratum_weight.sum()
    assert retained>0
    v["stratum_weight"] /= retained
    v["weight"] /= retained
    return v


def exact_survival_tests(d):
    """Two-sided conditional label tests, within each stratum for a pair of profiles."""
    assert d.id.is_unique and np.allclose(d.rmst365_lo,d.rmst365_hi)
    tests=[]
    for a,b in combinations(GROUPS,2):
        pair=d[d.profile.isin([a,b])]
        possible=np.zeros(1)
        actual=0.
        for _,cell in pair.groupby("stratum"):
            y=cell.rmst365_lo.to_numpy()
            exposed=cell.profile.eq(a).to_numpy()
            n1=int(exposed.sum()); n0=len(y)-n1
            weight=cell.stratum_weight.iloc[0]
            actual+=weight*(y[exposed].mean()-y[~exposed].mean())
            null=[]
            for idx in combinations(range(len(y)),n1):
                subtotal=y[list(idx)].sum()
                null.append(weight*(subtotal/n1-(y.sum()-subtotal)/n0))
            assert len(null)==comb(len(y),n1)
            possible=np.add.outer(possible,null).reshape(-1)
        p=np.mean(np.abs(possible)>=abs(actual)-1e-8)
        tests.append(dict(first=a,second=b,observed_days=actual,assignments=len(possible),p=p))
    tests.sort(key=lambda t:t["p"])
    adj=0.
    for i,t in enumerate(tests):
        adj=max(adj,min(1.,t["p"]*(len(tests)-i)))
        t["p_holm"]=adj
    return tests


if __name__=="__main__":
    v=anchors()
    profile_rows=[]; contrast_rows=[]; registers=[]
    for label,traced,first in [("primary",True,True),("all_cohorts",False,True),
                               ("all_visits_traced",True,False),("all_visits_all_cohorts",False,False)]:
        d=endpoints(population(v,traced,first))
        rows,diff=summarize(d,label,independent=first)
        profile_rows.extend(rows); contrast_rows.extend(diff)
        print(label,"visits, animals, strata:",len(d),d.id.nunique(),d.stratum.nunique())
        if label=="primary":
            save("leave_one_stratum_out.csv",omit_strata(d))
            save("permutation_survival.csv",exact_survival_tests(d))
            fully_observed=complete_strata(d)
            p,c=summarize(fully_observed,"complete_strata",independent=True)
            profile_rows.extend(p); contrast_rows.extend(c)
        columns=KEYS+["stratum","profile","id","age_assess","stratum_weight","weight","nominal",
                      "observed_gap","last_follow_days","death_days","death_sched"]
        columns += [c for c in d.columns if c.endswith(("_lo","_hi"))]
        registers.append(d[columns].assign(population=label))
    save("observations.csv",pd.concat(registers))
    save("profiles.csv",profile_rows)
    save("contrasts.csv",contrast_rows)
