"""Reproduce the two analyses. Run with Python, pandas, numpy and scipy."""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
import hashlib
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent
INPUT = OUT / "inputs"
KEY = ["Block", "Subplot", "Position"]


def build_panel():
    archive = INPUT / "acacia.zip"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == "e14f8d6a85dde7dcd71de8358dc07a1e94f682653198772e84c5d8260589ae1e"
    with ZipFile(archive) as z:
        def table(name):
            paths = [p for p in z.namelist() if p.endswith("/" + name) and not p.startswith("__")]
            assert len(paths) == 1
            return pd.read_csv(BytesIO(z.read(paths[0])), low_memory=False)
        t = table("working_copy_treatment_timeline_for_James.csv")
        w = table("working_copy_weekly.csv")
        photo = table("Postfire_score2.csv")
        raw = table("datasheet_dig_measure_entering (MIGUNGA).csv")
        fire = table("fire_datasheet_cleaned.csv")
        raw_visits = []
        for week in [14, 15, 16]:
            path = next(n for n in z.namelist() if f"/Week{week}_" in n and n.endswith(".csv") and not n.startswith("__"))
            visit = pd.read_csv(BytesIO(z.read(path)), low_memory=False)
            visit = visit[KEY + ["Post-fire Regrowth"]].dropna(subset=KEY).copy()
            visit["WeekNo"] = week
            visit["raw_sprout"] = pd.to_numeric(visit.pop("Post-fire Regrowth"), errors="coerce")
            raw_visits.append(visit)
    assert not w.duplicated(["Code", "WeekNo"]).any()
    t = t[t.Fire.eq("Fire") & t.Acacia.eq(1)].copy()
    assert len(t) == 240
    t["burn"] = pd.to_datetime(t.Date_Time_for_Fire_Treatment).dt.normalize()
    sow = t.Cohort.map({1: "2023-03-01", 2: "2023-03-18", 3: "2023-05-16"})
    t["age_days"] = (t.burn - pd.to_datetime(sow)).dt.days
    p = t.merge(photo[KEY + ["Appears Topkilled by Fire in Photo", "Date_for_GS_GL",
                              "Topkill_from_photo_and_data"]], on=KEY, validate="1:1")
    p = p[p["Appears Topkilled by Fire in Photo"].eq("Topkilled")].copy()
    assert len(p) == 147
    w9 = w[w.WeekNo.eq(9)][["Code", "Species", "Stem_Diameter_mm", "Date_Time_for_SD"]]
    p = p.merge(w9, on="Code", validate="1:1")
    assert (pd.to_datetime(p.Date_Time_for_SD.dropna()) < p.loc[p.Date_Time_for_SD.notna(), "burn"]).all()
    p["log_diameter"] = np.log(p.Stem_Diameter_mm.where(p.Stem_Diameter_mm.gt(0)))
    sched = w[["Code", "WeekNo", "Date_For_Regrowth", "Post_Fire_Regrowth"]].merge(
        p[["Code", "burn"]], on="Code", validate="m:1")
    sched["visit"] = pd.to_datetime(sched.Date_For_Regrowth, format="%d/%m/%Y")
    sched["day"] = (sched.visit - sched.burn).dt.days
    sched = sched[sched.day.between(24, 32)].copy()
    sched["distance"] = (sched.day - 28).abs()
    sched = sched.sort_values(["Code", "distance", "day"]).drop_duplicates("Code")
    p = p.merge(sched[["Code", "WeekNo", "visit", "day", "Post_Fire_Regrowth"]], how="left", validate="1:1")
    p = p.rename(columns={"Post_Fire_Regrowth": "sprout"})
    assert set(p.WeekNo.dropna()) <= {14,15,16}
    p = p.merge(pd.concat(raw_visits), on=KEY+["WeekNo"], how="left", validate="1:1")
    assert np.allclose(p.sprout, p.raw_sprout, equal_nan=True)
    assert (p.loc[p.visit.notna(), "visit"] > pd.to_datetime(p.loc[p.visit.notna(), "Date_for_GS_GL"], format="%d-%b-%y")).all()
    assert (p.burn < pd.to_datetime(p.Date_for_GS_GL, format="%d-%b-%y")).all()
    raw = raw.rename(columns={next(c for c in raw if c.startswith("Roots alive?")): "live_root",
                              "Stem green?": "live_stem", "Dig date": "dig_date"})
    p = p.merge(raw[KEY + ["live_root", "live_stem", "dig_date"]], on=KEY, validate="1:1")
    known = p.live_root.isin([0, 1]) & p.live_stem.isin([0, 1])
    p["dead_exam"] = np.where(known, (p.live_root.eq(0) & p.live_stem.eq(0)).astype(int), np.nan)
    p["dead_expanded"] = p.dead_exam.mask(~known & p.Ultimate_Fate.eq("Decomposed and Gone"), 1)
    dig = p.loc[known, "dig_date"].str.replace(r"^(\d{1,2}-[a-zA-Z]{3})$", r"\1-24", regex=True)
    assert (pd.to_datetime(dig, format="%d-%b-%y") > p.loc[known, "visit"]).all()
    fire = fire[fire.Block.ne("Pilot")].copy()
    for k in KEY[:2]:
        fire[k] = fire[k].astype(int)
    fire["peak_C"] = fire[["T1.Maxtemp.C", "T2.Maxtemp.C"]].mean(axis=1)
    p = p.merge(fire[KEY[:2] + ["peak_C"]], on=KEY[:2], validate="m:1")
    p["dry"] = p.Drought.eq("Drought").astype(int)
    p["clip"] = p.Herbivory.eq("Herbivory").astype(int)
    p.to_csv(OUT / "acacia_panel.csv", index=False)
    return p.dropna(subset=["sprout"]).copy()


def predict(train, test, y, continuous, binary=(), categorical=(), weights=None):
    a, b = [np.ones(len(train))], [np.ones(len(test))]
    for col in continuous:
        x, v = train[col], test[col]
        med = x.median()
        if pd.isna(med):
            continue
        x0 = x.fillna(med)
        scale = np.std(x0) or 1.0
        a.append((x0 - x0.mean()) / scale)
        b.append((v.fillna(med) - x0.mean()) / scale)
        if x.isna().any():
            a.append(x.isna())
            b.append(v.isna())
    for col in binary:
        a.append(train[col])
        b.append(test[col])
    for col in categorical:
        for val in sorted(train[col].dropna().unique()):
            a.append(train[col].eq(val))
            b.append(test[col].eq(val))
    x, v = np.column_stack(a).astype(float), np.column_stack(b).astype(float)
    w = np.ones(len(y)) if weights is None else np.asarray(weights)
    y = np.asarray(y)
    def objective(beta):
        eta = x @ beta
        pen = beta.copy()
        pen[0] = 0
        return (w @ (np.logaddexp(0, eta) - y * eta) + (pen @ pen)/2,
                x.T @ (w * (expit(eta) - y)) + pen)
    fit = minimize(objective, np.zeros(x.shape[1]), jac=True, method="BFGS",
                   options={"gtol": 1e-6})
    assert fit.success or np.max(np.abs(fit.jac)) < 1e-5, fit.message
    return expit(v @ fit.x)


def acacia_predict(p):
    rows, unresolved = [], []
    for outcome in ("dead_exam", "dead_expanded"):
        sub = p.dropna(subset=[outcome])
        for block, test in p.groupby("Block"):
            train = sub[sub.Block.ne(block)]
            assert not set(train.Code) & set(test.Code)
            pred = test[["Code", "Block", "Subplot", "dry", "Cohort", "sprout", outcome]].copy()
            pred = pred.rename(columns={outcome: "dead"})
            pred["outcome"] = outcome
            for name, markers in [("base", []), ("with_sprout", ["sprout"])]:
                pred[name] = predict(train, test, train[outcome],
                                     ["age_days", "log_diameter", "peak_C", "day"],
                                     ["dry", "clip"] + markers, ["Species"])
            rows.append(pred.dropna(subset=["dead"]))
            if outcome == "dead_exam":
                # With frozen predictions, the paired loss difference is affine in a binary outcome.
                gain_alive = pred.base**2 - pred.with_sprout**2
                gain_dead = (1-pred.base)**2 - (1-pred.with_sprout)**2
                observed = (pred.base-pred.dead)**2 - (pred.with_sprout-pred.dead)**2
                pred["gain_low"] = observed.fillna(np.minimum(gain_alive, gain_dead))
                pred["gain_high"] = observed.fillna(np.maximum(gain_alive, gain_dead))
                unresolved.append(pred)
    preds = pd.concat(rows, ignore_index=True)
    preds.to_csv(OUT / "heldout_acacia.csv", index=False)
    pd.concat(unresolved).to_csv(OUT / "heldout_missing_bounds.csv", index=False)
    scores = []
    for outcome, sub in preds.groupby("outcome"):
        for factor, groups in [("all", [("all", sub)]), ("block", sub.groupby("Block")),
                               ("drought", sub.groupby("dry"))]:
            for val, group in groups:
                values = [np.mean((group[col] - group.dead)**2) for col in ("base", "with_sprout")]
                scores.append([outcome, factor, val, len(group), *values, values[0]-values[1]])
    pd.DataFrame(scores, columns=["outcome","group","value","n","base","with_sprout","gain"]).to_csv(
        OUT / "acacia_scores.csv", index=False)


def age_contrasts(p):
    # Equal target environment across ages, pooled weights fixed before dropping unknown outcomes.
    ext = p[p.Cohort.isin([1, 3])].copy()
    effects, bounds = [], []
    for (dry, clip), s in ext.groupby(["dry", "clip"]):
        wt = len(s)/len(ext)
        rows = [s[s.Cohort.eq(a)] for a in [1, 3]]
        low = [g.dead_exam.sum()/len(g) for g in rows]
        high = [(g.dead_exam.sum()+g.dead_exam.isna().sum())/len(g) for g in rows]
        bounds.append([dry,clip,wt,low[0]-high[1],high[0]-low[1]])
        for outcome in ["dead_exam", "dead_expanded"]:
            g1, g3 = [g.dropna(subset=[outcome]) for g in rows]
            assert len(g1) and len(g3)
            delta = g1[outcome].mean() - g3[outcome].mean()
            probs = [g.sprout.value_counts(normalize=True).reindex([0,1],fill_value=0) for g in [g1,g3]]
            risks = [g.groupby("sprout")[outcome].mean().reindex([0,1]) for g in [g1,g3]]
            comp = within = np.nan
            if all(r.notna().all() for r in risks):
                comp = ((probs[0]-probs[1]) * (risks[0]+risks[1])/2).sum()
                within = ((risks[0]-risks[1]) * (probs[0]+probs[1])/2).sum()
                assert np.isclose(comp + within, delta)
            effects.append([dry,clip,wt,outcome,len(g1),len(g3),g1.sprout.mean(),g3.sprout.mean(),
                            g1[outcome].mean(),g3[outcome].mean(),delta,comp,within])
    pd.DataFrame(effects,columns=["dry","clip","weight","outcome","n_old","n_young","sprout_old","sprout_young",
                                 "risk_old","risk_young","delta","composition","within"]).to_csv(
                                     OUT/"age_decomposition.csv",index=False)
    pd.DataFrame(bounds,columns=["dry","clip","weight","lower","upper"]).to_csv(OUT/"missing_bounds.csv",index=False)
    marker_bounds = []
    for (dry,clip), s in p.groupby(["dry","clip"]):
        counts = s.groupby("sprout").dead_exam.agg(["sum","count","size"])
        low = counts["sum"]/counts["size"]
        high = low + 1 - counts["count"]/counts["size"]
        marker_bounds.append([dry,clip,len(s)/len(p),low[0]-high[1],high[0]-low[1]])
    pd.DataFrame(marker_bounds,columns=["dry","clip","weight","lower","upper"]).to_csv(OUT/"marker_missing_bounds.csv",index=False)


def oak_transfer():
    train = pd.read_csv(INPUT / "oak_table1.csv").dropna(subset=["pct2"])
    successes = (train.pct2 * train.n / 100).round()
    assert np.allclose((100*successes/train.n).round(1), train.pct2)
    test = pd.read_csv(INPUT / "ishikawa.csv")
    test["observed"] = test.alive_sprout / test.n
    for label, cols in [("environment", ["elevation","slope"]), ("age", ["age"]),
                        ("environment_age", ["elevation","slope","age"])]:
        prob = predict(train, test, successes/train.n, cols, weights=train.n)
        test["prob_"+label] = prob
        q = test.observed
        test["brier_"+label] = q*(1-prob)**2 + (1-q)*prob**2
    assert list(test.age) == [24, 45, 60, 80, 18, 60]
    test.to_csv(OUT/"external_oak.csv",index=False)


if __name__ == "__main__":
    panel = build_panel()
    acacia_predict(panel)
    # Retrospective sensitivity on plants with confirmation of their initial injury.
    # This restriction uses later information, hence it is not the prospective test.
    stricter = panel[panel.Topkill_from_photo_and_data.eq("Topkilled")]
    for y in ["dead_exam", "dead_expanded"]:
        print("Confirmatory injury classification (retrospective)", y,
              stricter.groupby("sprout")[y].agg(["count","sum"]).to_dict())
    age_contrasts(panel)
    oak_transfer()
