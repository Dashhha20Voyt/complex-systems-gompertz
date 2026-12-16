"""Reproduce the two landmark comparisons. See protocol.txt for estimands and sources."""
import hashlib
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta


OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1] / "work"


def crown(s):
    s = s.astype("string").str.strip().str.upper()
    value = pd.to_numeric(s.str.extract(r"L([1-4])", expand=False))
    return value.mask(s.eq("F") | s.str.fullmatch(r"W[1-4]"), 0)


def sprout(s):
    s = s.astype("string").str.strip().str.upper()
    s = s.replace({"T": "1", "F": "0"})
    v = pd.to_numeric(s, errors="coerce")
    return v.gt(0).where(v.notna())


def trees():
    base = WORK / "replacement-test"
    visits = pd.read_csv(base / "hf002-02-experiment.csv", encoding="latin1", low_memory=False)
    injury = pd.read_csv(base / "hf002-03-damage-exp.csv", encoding="latin1", low_memory=False)
    visits = visits[visits.year.between(1990, 1997)].copy()
    assert not visits.duplicated(["tree", "year"]).any()
    visits["crown"] = crown(visits.leaf)
    sprouts = ["basp", "trsp", "brsp"]
    for col in ["basp","trsp"]:
        # Numeric register codes: basal counts above 15 include enumerated bands.
        visits[col+"_code"] = pd.to_numeric(visits[col], errors="coerce")
    for col in sprouts:
        visits[col] = sprout(visits[col])
    measured = visits[["crown", *sprouts]].notna().all(axis=1)
    positive = visits.crown.gt(0).fillna(False) | visits[sprouts].eq(True).any(axis=1)
    visits["green"] = positive.where(positive | measured)
    visits["death_proxy"] = (visits.cond.str.upper().eq("D") & visits.green.eq(False)).astype(float).where(measured & visits.cond.str.upper().isin(["D", "L"]))
    visit = {y: g.set_index("tree") for y, g in visits.groupby("year")}
    d = visit[1992].copy()
    d["id"] = d.index.astype(str)
    d["arm"] = injury[injury.year.eq(1990)].set_index("tree").dam_90.map({
        "UPRT": "A", "RTBR": "A", "SNAP": "B", "CRSN": "B", "STSN": "B"})
    d["strip"] = (d.y // 40).clip(upper=3)
    d["dbhbin"] = visit[1990].dbh // 10
    old = visit[1991].crown.reindex(d.index)
    d["episode"] = np.where(d.crown.gt(2), "none",
                            np.where(old.gt(2), "new", "repeat"))
    d["endpoint"] = visit[1993].death_proxy
    later = pd.concat([visit[y].green.rename(y) for y in range(1994, 1998)], axis=1)
    d["persistent"] = d.endpoint.mask(d.endpoint.eq(1) & later.eq(True).any(axis=1), 0)
    d.loc[d.persistent.eq(1) & later.isna().any(axis=1), "persistent"] = np.nan
    d = d[visit[1990].cond.isin(["L", "M"]) & d.green.eq(True) & old.notna()].copy()
    keys = ["species", "can_90", "strip", "crown", *sprouts, "episode"]
    return d.dropna(subset=keys+["arm"]), keys


def mice():
    base = WORK / "g7src"
    sys.path.extend(str(f) for f in base.glob("*.whl"))
    import rdata
    with zipfile.ZipFile(base / "mouse12b.zip") as archive:
        name, = [s for s in archive.namelist() if s.endswith(".RData")]
        a = rdata.read_rda(io.BytesIO(archive.read(name)))["merged_dat"].copy()
    a["id"] = a.data_type.astype(str) + "/" + a["Mouse.ID"].astype(str)
    a = a.sort_values(["id", "age_assess"]).copy()
    assert not a.duplicated(["id", "age_assess"]).any()
    groups = a.groupby("id", observed=True)
    assert groups.age_death.nunique().max() == 1
    last = groups.age_assess.transform("max")
    death = groups.age_death.transform("max")
    inconsistent = death.lt(last)
    horizon = a.age_assess + 365
    a["endpoint"] = np.select([death.le(horizon), death.gt(horizon) | last.ge(horizon)],
                              [1., 0.], default=np.nan)
    a.loc[inconsistent, "endpoint"] = np.nan
    # All source cohorts retained, including those with no death records.
    # Match first and report missing endpoints separately to avoid selection by outcome.
    past = groups.Gait_disorders.shift()
    a["gap"] = a.age_assess - groups.age_assess.shift()
    gait = a.Gait_disorders
    a["episode"] = np.where(gait.eq(0), "none", np.where(past.eq(0), "new", "repeat"))
    a["gapbin"] = (a.gap // 28).where(gait.gt(0), -1)
    a["gapexact"] = a.gap.where(gait.gt(0), -1)
    a["agebin"] = a.age_assess // 28
    a["severity"] = a[["Kyphosis", "Tail_stiffening"]].max(axis=1)
    a["arm"] = np.where(a.Kyphosis.gt(0), "A", "B")
    keys = ["data_type", "facility", "diet", "sex", "strain", "agebin", "gapbin", "severity",
            "Gait_disorders", "Forelimb_grip_strength", "Vestibular_disturbance", "episode"]
    eligible = (past.notna() & a.gap.gt(0) & a.Kyphosis.notna() & a.Tail_stiffening.notna()
                & (a.Kyphosis.gt(0) ^ a.Tail_stiffening.gt(0)))
    d = a.loc[eligible].dropna(subset=keys)
    for col in ["facility","diet","sex","strain"]:
        d = d[~d[col].astype(str).str.strip().str.lower().isin(["unknown","unreported","na","n/a",""])]
    return d.drop_duplicates("id").copy(), keys


def match(frame, keys):
    d = frame.dropna(subset=keys).copy()
    d["order"] = [hashlib.sha256(i.encode()).hexdigest() for i in d.id]
    d = d.sort_values("order")
    d["rep"] = d.groupby(keys+["arm"], observed=True).cumcount()
    index = keys+["rep"]
    fields = index + ["id", "endpoint"] + (["persistent"] if "persistent" in d else [])
    return d.loc[d.arm.eq("A"), fields].merge(d.loc[d.arm.eq("B"), fields], on=index,
                                               suffixes=("_A", "_B"), validate="1:1")


def cp(n, k):
    tail = .0125  # two two-sided 97.5% intervals give at least 95% simultaneous coverage
    return (beta.ppf(tail, k, n-k+1) if k else 0.,
            beta.ppf(1-tail, k+1, n-k) if k < n else 1.)


def describe(p, field):
    a, b = p[field+"_A"], p[field+"_B"]
    ok = a.notna() & b.notna()
    n = int(ok.sum())
    ab = int((a.eq(1) & b.eq(0)).sum())
    ba = int((a.eq(0) & b.eq(1)).sum())
    lo1, hi1 = cp(n, ab) if n else (np.nan, np.nan)
    lo2, hi2 = cp(n, ba) if n else (np.nan, np.nan)
    return dict(pairs=len(p), complete=n, events_A=int(a[ok].sum()), events_B=int(b[ok].sum()),
                only_A=ab, only_B=ba, difference=(ab-ba)/n if n else np.nan,
                low95=lo1-hi2, high95=hi1-lo2,
                missing_bound_low=(a.fillna(0)-b.fillna(1)).mean(),
                missing_bound_high=(a.fillna(1)-b.fillna(0)).mean())


def all_matchings(d, keys, field):
    """Sharp sample bounds over all maximum-sized within-cell pairings and missing outcomes."""
    low = high = count = n_a = n_b = 0
    for _, cell in d.dropna(subset=keys).groupby(keys, observed=True):
        a = cell.loc[cell.arm.eq("A"), field]
        b = cell.loc[cell.arm.eq("B"), field]
        k = min(len(a), len(b))
        if not k:
            continue
        n_a += len(a)
        n_b += len(b)
        count += k
        low += a.fillna(0).nsmallest(k).sum() - b.fillna(1).nlargest(k).sum()
        high += a.fillna(1).nlargest(k).sum() - b.fillna(0).nsmallest(k).sum()
    return dict(pairs=count, in_shared_cells_A=n_a, in_shared_cells_B=n_b,
                min_difference=low/count if count else np.nan, max_difference=high/count if count else np.nan)


if __name__ == "__main__":
    summary, bounds = [], []
    for taxon, read in [("tree", trees), ("mouse", mice)]:
        d, keys = read()
        stricter = keys+(["dbhbin"] if taxon == "tree" else ["age_assess","gapexact"])
        variants = [("primary", keys), ("stricter", stricter)]
        if taxon == "tree":
            variants.append(("reserve_amount_sensitivity", stricter+["basp_code", "trsp_code"]))
        for mode, cols in variants:
            p = match(d, cols)
            assert not p.id_A.duplicated().any() and not p.id_B.duplicated().any()
            p.to_csv(OUT/f"{taxon}_{mode}_pairs.tsv", sep="\t", index=False)
            for name, group in [("all", p), ("current_deficit", p[p.episode.ne("none")]),
                                ("no_current_deficit", p[p.episode.eq("none")])]:
                for field in (["endpoint","persistent"] if taxon == "tree" else ["endpoint"]):
                    mask = (d.episode.ne("none") if name == "current_deficit" else
                            d.episode.eq("none") if name == "no_current_deficit" else
                            pd.Series(True, index=d.index))
                    span = all_matchings(d[mask], cols, field)
                    assert span["pairs"] == len(group)
                    bounds.append(dict(taxon=taxon, matching=mode, subgroup=name, endpoint=field, **span))
                    summary.append(dict(taxon=taxon, matching=mode, subgroup=name,
                                        endpoint=field, eligible_A=int(d.arm.eq("A").sum()),
                                        eligible_B=int(d.arm.eq("B").sum()), **describe(group, field)))
    result = pd.DataFrame(summary)
    result.to_csv(OUT/"results.tsv", sep="\t", index=False, float_format="%.6f")
    pd.DataFrame(bounds).to_csv(OUT/"matching_bounds.tsv", sep="\t", index=False, float_format="%.6f")
    print(result.round(3).to_string(index=False))
