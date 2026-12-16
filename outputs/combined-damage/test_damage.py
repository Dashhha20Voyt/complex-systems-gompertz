"""Retrospective check of a common damage rule in trees and mice.

Inputs: https://doi.org/10.6073/pasta/48f023e608ce998122bf3c53416de837
and data for https://doi.org/10.1093/gerona/glag167 (local mouse12b archive).
Each row is one individual's first assessment. No validation outcomes set the
domain definitions, threshold, or logistic regularization.
"""
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit


OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1] / "work"
MOUSE = {
    "skin": "Alopecia Loss_of_fur_colour Dermatitis Loss_of_whiskers Coat_condition Piloerection",
    "movement": "Kyphosis Tail_stiffening Gait_disorders Tremor Forelimb_grip_strength Vestibular_disturbance",
    "senses": "Hearing_loss Cataracts Corneal_capacity Eye_discharge_swelling Microphthalmia Vision_loss Menace_reflex",
    "viscera": "Tumours Distended_abdomen Rectal_prolapse Vaginal_uterine_penile_prolapse Diarrhoea malocclusion",
    "general": "Temp_score BW_score Body_condition_score Mouse_grimace_scale",
    "airways": "Nasal_discharge Breathing_rate_depth",
}
TREE = {
    "uprooting": "UPRT RTBR",
    "bole": "BENT LEAN SNAP CRSN STSN SHAT",
    "branches": "TPSN MASN MISN",
    "wounds": "CASC CHSC TRSC ambiguous_scar",
    "decay": "rot",
}


def features(frame, groups, binary_types=False):
    items = [i for spec in groups.values() for i in spec.split()]
    assert len(items) == len(set(items))
    measured = frame[items].notna()
    assert frame[items].stack().dropna().between(0, 1).all()
    lower, upper, severity = [], [], []
    for spec in groups.values():
        s = frame[spec.split()]
        affected = s.ge(.5).any(axis=1)
        lower.append(affected)
        upper.append(affected | s.isna().any(axis=1))
        severity.append(s.max(axis=1) if binary_types else s.mean(axis=1))
    frame["domains"] = pd.concat(lower, axis=1).sum(axis=1)
    frame["flag"] = frame.domains.ge(2).astype(int)
    frame["possible_flag"] = pd.concat(upper, axis=1).sum(axis=1).ge(2).astype(int)
    frame["burden"] = pd.concat(severity, axis=1).mean(axis=1, skipna=False)
    frame["coverage"] = measured.mean(axis=1)
    return items


def mice():
    src = WORK / "g7src"
    sys.path.extend(str(f) for f in src.glob("*.whl"))
    import rdata
    with zipfile.ZipFile(src / "mouse12b.zip") as z:
        name, = [s for s in z.namelist() if s.endswith(".RData")]
        a = rdata.read_rda(io.BytesIO(z.read(name)))["merged_dat"].copy()
    a["id"] = a.data_type.astype(str) + "/" + a["Mouse.ID"].astype(str)
    assert not a.duplicated(["id", "age_assess"]).any()
    assert a.groupby("id").age_death.nunique().max() == 1
    a["fold"] = a.data_type.astype(str)
    with_dates = set(a.loc[a.age_death.notna(), "fold"])
    a["last"] = a.groupby("id").age_assess.transform("max")
    a["death"] = a.groupby("id").age_death.transform("max")
    d = a.sort_values("age_assess").drop_duplicates("id").copy()
    print("Mice before selection", len(d), "cohorts", d.fold.nunique())
    d = d[d.fold.isin(with_dates)].copy()
    assert set(a.columns[a.columns.get_loc("Temp_score"):a.columns.get_loc("lifespan_perc")]) == {
        i for spec in MOUSE.values() for i in spec.split()}
    items = features(d, MOUSE)
    known_death = d.death.where(d.death.ge(d["last"]))
    horizon = d.age_assess + 365
    d["event"] = np.select([known_death.le(horizon), known_death.gt(horizon) | d["last"].ge(horizon)],
                           [1., 0.], default=np.nan)
    d["age_years"] = d.age_assess / 365.25
    d["age_squared"] = d.age_years ** 2
    d["age_band"] = np.where(d.age_assess.lt(548), "<18m", "18m+")
    print("Mice in cohorts with death dates", len(d))
    d = d[d.coverage.ge(.8) & d.burden.notna()].copy()
    cats = ["facility", "diet", "sex", "strain"]
    for col in cats:
        d[col] = d[col].astype("string").fillna("unreported").astype(str)
    return d, items, ["age_years", "age_squared", "coverage"], cats


def trees():
    src = WORK / "replacement-test"
    visits = pd.read_csv(src / "hf002-02-experiment.csv", encoding="latin1", low_memory=False)
    injury = pd.read_csv(src / "hf002-03-damage-exp.csv", encoding="latin1", low_memory=False)
    d = visits[visits.year.eq(1990) & visits.cond.isin(["L", "M"])].merge(
        injury[injury.year.eq(1990)][["tree", "dam_90", "sec_dam_90", "cause", "rot"]],
        on="tree", validate="1:1")
    next_visit = visits[visits.year.eq(1991)].set_index("tree")
    assert set(d.tree) <= set(next_visit.index)
    s = next_visit.loc[d.tree].reset_index()
    assert s.cond.isin(["L", "D"]).all()
    assert s[["basp", "trsp", "brsp"]].isin(["T", "F"]).all().all() and s.leaf.notna().all()
    sprouts = s[["basp", "trsp", "brsp"]].eq("T").any(axis=1)
    living = s.leaf.str.contains("L", regex=False) | sprouts
    d["event"] = (s.cond.eq("D") & ~living).to_numpy(dtype=float)
    print("Tree crown recorded dead", s.cond.eq("D").sum(), "of which sprouted",
          (s.cond.eq("D") & sprouts).sum())
    # A later green sprout on the tagged tree is evidence against irreversible
    # loss at the 1991 visit. Later observations never enter the predictors.
    follow = visits[visits.tree.isin(d.loc[d.event.eq(1), "tree"]) &
                    visits.year.between(1992, 1996)].copy()
    assert not follow.duplicated(["tree", "year"]).any()
    assert follow.groupby("tree").year.nunique().eq(5).all()
    positive = follow.leaf.str.contains("L", regex=False, na=False)
    for col in ("basp", "trsp", "brsp"):
        positive |= follow[col].eq("T") | pd.to_numeric(follow[col], errors="coerce").gt(0)
    later_sign = set(follow.loc[positive, "tree"])
    d["persistent_proxy"] = d.event.where(~d.tree.isin(later_sign), 0.)
    print("Trees later showing positive signs", len(later_sign))
    # Count the ambiguous scrape as one wound irrespective of its cause.
    codes = (d.dam_90 + " " + d.sec_dam_90.str.replace("TRSC?CASC", "ambiguous_scar", regex=False)).str.split()
    assert set().union(*codes.map(set)) <= {"STND", "NONE"} | {
        i for spec in TREE.values() for i in spec.split()}
    for c in set().union(*codes.map(set)) - {"STND", "NONE"}:
        d[c] = [float(c in t) for t in codes]
    d["rot"] = d.rot.map({True: 1., False: 0.})
    assert d.rot.notna().all()
    items = features(d, TREE, binary_types=True)
    d["fold"] = (d.y // 40).clip(upper=3).astype(int).astype(str)
    d["id"] = d.tree.astype(str)
    d["log_dbh"] = np.log(d.dbh)
    # Cause is deliberately excluded: it was coded only for damaged trees.
    return d, items, ["log_dbh", "x", "y"], ["species", "can_90"]


def forecast(d, items, nums, cats):
    # Within-fold standardization/imputation, fixed L2 shrinkage, unseen category
    # mapped to zero. The test stratum never recalibrates the probability.
    methods = {"base": [], "flag": ["flag"], "burden": ["burden"], "profile": items}
    for fold in sorted(d.fold.unique()):
        train = d[d.fold.ne(fold) & d.event.notna()]
        test = d[d.fold.eq(fold)]
        assert set(train.id).isdisjoint(test.id)
        for key, extra in methods.items():
            cols = nums + extra
            med = train[cols].median().fillna(0)
            a = train[cols].fillna(med)
            center = a.mean()
            scale = a.std(ddof=0).replace(0, 1)
            onehot = pd.get_dummies(train[cats], dtype=float)
            test_hot = pd.get_dummies(test[cats], dtype=float).reindex(columns=onehot.columns, fill_value=0)
            x = np.column_stack([np.ones(len(train)), (a-center)/scale, onehot]).astype(float)
            xt = np.column_stack([np.ones(len(test)), (test[cols].fillna(med)-center)/scale, test_hot]).astype(float)
            y = train.event.to_numpy(dtype=float)
            def loss(beta):
                xb = x @ beta
                penalty = beta.copy()
                penalty[0] = 0
                return (np.logaddexp(0, xb).sum() - y @ xb + .5 * (penalty @ penalty),
                        x.T @ (expit(xb) - y) + penalty)
            fitted = minimize(loss, np.zeros(x.shape[1]), jac=True, method="L-BFGS-B",
                              options={"maxiter": 1000, "ftol": 1e-12})
            assert fitted.success, fitted.message
            d.loc[test.index, "p_" + key] = expit(xt @ fitted.x)
    return methods


def evaluate(name, d, methods):
    fields = ["id", "fold", "event", "coverage", "domains", "flag", "possible_flag",
              "burden", *["p_" + k for k in methods]]
    if "age_band" in d:
        fields.append("age_band")
    if "persistent_proxy" in d:
        fields.append("persistent_proxy")
    d[fields].to_csv(OUT / (name + "_predictions.csv"), index=False)
    k = d[d.event.notna()]
    print(name, "scored", len(k), "unresolved", len(d)-len(k),
          "uncertain flag", int((d.flag != d.possible_flag).sum()))
    print(pd.crosstab(k.flag, k.event).to_string())
    losses = []
    for group, part in [("all", d), *list(d.groupby("fold"))]:
        h = part[part.event.notna()]
        for method in methods:
            p = part["p_" + method]
            b = part.p_base
            gain0 = b**2 - p**2
            gain1 = (1-b)**2 - (1-p)**2
            gain = np.where(part.event.eq(1), gain1, gain0)
            lo = np.where(part.event.isna(), np.minimum(gain0, gain1), gain)
            hi = np.where(part.event.isna(), np.maximum(gain0, gain1), gain)
            losses.append(dict(sample=name, group=group, model=method, known=len(h), unresolved=len(part)-len(h),
                               events=int(h.event.sum()), observed=h.event.mean(), predicted=h["p_"+method].mean(),
                               brier=((h["p_"+method]-h.event)**2).mean(),
                               gain=((h.p_base-h.event)**2-(h["p_"+method]-h.event)**2).mean(),
                               gain_all_lower=lo.mean(), gain_all_upper=hi.mean()))
    if "age_band" in k:
        print(k.groupby("age_band")[["event", "flag", "p_base", "p_flag", "p_burden", "p_profile"]].mean())
    return losses


if __name__ == "__main__":
    results = []
    for name, load in [("tree", trees), ("mouse", mice)]:
        panel, items, nums, cats = load()
        assert panel.id.is_unique and panel[nums + cats].notna().all().all()
        methods = forecast(panel, items, nums, cats)
        results.extend(evaluate(name, panel, methods))
        if name == "tree":
            persistent = panel.assign(event=panel.persistent_proxy).copy()
            methods = forecast(persistent, items, nums, cats)
            results.extend(evaluate("tree_persistent", persistent, methods))
        elif name == "mouse":
            # Sensitivity to incomplete examinations: allow every unrecorded
            # symptom to be abnormal. Refit the alternative threshold in training.
            upper = panel.assign(flag=panel.possible_flag).copy()
            methods = forecast(upper, items, nums, cats)
            results.extend(evaluate("mouse_missing_upper", upper, methods))
    result = pd.DataFrame(results)
    result.to_csv(OUT / "scores.csv", index=False)
    print(result[result.group.eq("all")].to_string(index=False))
