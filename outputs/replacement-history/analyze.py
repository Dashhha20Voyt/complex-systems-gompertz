"""Reproduce the two-visit analysis and the audit of adult oak follow-up."""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import prior_analysis as prior

OUT = Path(__file__).resolve().parent
KEY = prior.KEY


def two_visits():
    early = prior.build_panel()
    visits = []
    with ZipFile(OUT / "inputs/acacia.zip") as z:
        for week in range(15, 20):
            names = [n for n in z.namelist() if f"/Week{week}_" in n and n.endswith(".csv") and not n.startswith("__")]
            assert len(names) == 1
            visit = pd.read_csv(BytesIO(z.read(names[0]))).dropna(subset=KEY).copy()
            visit["late_date"] = pd.to_datetime(visit["Date for Regrowth"], format="%d/%m/%Y")
            group = visit.groupby(KEY[:2]).late_date
            assert (group.nunique() == 1).all()
            visit["late_date"] = group.transform("first")
            visit["late"] = pd.to_numeric(visit["Post-fire Regrowth"], errors="coerce")
            assert visit.late.dropna().isin([0,1]).all()
            visit["late_week"] = week
            visits.append(visit[KEY + ["late_week","late_date","late"]])
    all_dates = pd.concat(visits).merge(early[KEY+["Code","burn"]], on=KEY, validate="m:1")
    all_dates["day2"] = (all_dates.late_date-all_dates.burn).dt.days
    valid = all_dates[all_dates.day2.between(45,53)].copy()
    valid["distance"] = (valid.day2-49).abs()
    late = valid.sort_values(["Code","distance","day2"]).drop_duplicates("Code")
    p = early.merge(late[["Code","day2","late_date","late","late_week"]], on="Code",how="left",validate="1:1")
    p["history"] = p.sprout.astype("Int64").astype("string")+p.late.astype("Int64").astype("string")
    follow = all_dates.merge(p.loc[p.history.eq("10"),["Code","late_date"]].rename(columns={"late_date":"index_date"}),
                             on="Code",validate="m:1")
    follow = follow[follow.late_date.gt(follow.index_date)]
    follow[["Code","index_date","late_date","day2","late"]].to_csv(OUT/"followup_after_loss.csv",index=False)
    # Field notes may override interpretation of a binary recording. Retain the raw measurement.
    p["root_dead"] = 1-p.live_root
    assert p.root_dead.equals(p.dead_exam)
    examined = p.root_dead.notna() & p.late_date.notna()
    dates = p.loc[examined,"dig_date"].str.replace(r"^(\d{1,2}-[a-zA-Z]{3})$", r"\1-24", regex=True)
    assert (pd.to_datetime(dates,format="%d-%b-%y") > p.loc[examined,"late_date"]).all()
    assert (p.late_date.dropna() > p.loc[p.late_date.notna(),"visit"]).all()
    p.to_csv(OUT/"two_visits.csv",index=False)
    return p.dropna(subset=["history"]).copy()


def counts(p):
    results = []
    for kind, groups in [("all",[("all",p)]),("drought",p.groupby("dry")),
                         ("retrospective_injury",p.groupby("Topkill_from_photo_and_data")),
                         ("cohort",p.groupby("Cohort")),("block",p.groupby("Block"))]:
        for val, sub in groups:
            for h in ["00","01","10","11"]:
                g = sub[sub.history.eq(h)]
                n, k, deaths = len(g), g.root_dead.count(), int(g.root_dead.sum())
                results.append([kind,val,h,n,k,deaths,k-deaths,n-k,deaths/n if n else np.nan,
                                (deaths+n-k)/n if n else np.nan])
    pd.DataFrame(results,columns=["group","value","history","n","examined","dead","alive",
                                 "unknown","risk_low","risk_high"]).to_csv(OUT/"transition_counts.csv",index=False)


def compare(p):
    pred = []
    # The interaction distinguishes loss from persistence and delayed detection.
    p["both"] = p.sprout*p.late
    models = {"base":[], "early":["sprout"], "late_only":["late"],"history":["sprout","late","both"]}
    for endpoint in ["root_dead","dead_expanded"]:
        for block, test in p.groupby("Block"):
            train = p[p.Block.ne(block)].dropna(subset=[endpoint])
            assert set(train.Code).isdisjoint(test.Code)
            row = test[["Code","Block","Subplot","dry","Cohort","history",endpoint]].rename(
                columns={"history":"pattern",endpoint:"outcome"}).copy()
            row["endpoint"] = endpoint
            for name, markers in models.items():
                row[name] = prior.predict(train,test,train[endpoint],["age_days","log_diameter","peak_C","day","day2"],
                                          ["dry","clip"]+markers,["Species"])
            pred.append(row)
    held = pd.concat(pred,ignore_index=True)
    held.to_csv(OUT/"heldout.csv",index=False)
    stats = []
    for endpoint, whole in held.groupby("endpoint"):
        for kind, groups in [("all",[("all",whole)]),("drought",whole.groupby("dry")),
                             ("block",whole.groupby("Block")),("cohort",whole.groupby("Cohort"))]:
            for val, s in groups:
                g = s.dropna(subset=["outcome"])
                brier = {name: ((g[name]-g.outcome)**2).mean() for name in models}
                lo = hi = np.nan
                if endpoint == "root_dead":
                    f0 = s.early**2-s.history**2
                    f1 = (1-s.early)**2-(1-s.history)**2
                    obs = (s.early-s.outcome)**2-(s.history-s.outcome)**2
                    lo = obs.fillna(np.minimum(f0,f1)).mean()
                    hi = obs.fillna(np.maximum(f0,f1)).mean()
                stats.append([endpoint,kind,val,len(g),*brier.values(),brier["early"]-brier["history"],
                              brier["late_only"]-brier["history"],lo,hi])
    pd.DataFrame(stats,columns=["endpoint","group","value","n",*models,"gain_vs_early","gain_vs_late",
                                "gain_all_low","gain_all_high"]).to_csv(OUT/"scores.csv",index=False)


def adult_data():
    # Counts in Kotani Fig. 2 are read from a graph, approx. ±1 stump.
    prior.oak_transfer()
    jp = pd.read_csv(OUT/"external_oak.csv").query('series == "two_censuses"').copy()
    jp["first_season"] = [92,86,55,61]
    jp["next_if_early"] = jp.alive_sprout / jp.first_season
    jp["second_min"] = jp.alive_sprout/jp.n
    jp["second_max"] = (jp.alive_sprout + jp.n-jp.first_season)/jp.n
    # Earlier comparison scored the documented retained sprouts against the entire starting cohort.
    # Bound the target of any live sprout, allowing all possible late appearances.
    a,b = jp.prob_environment,jp.prob_environment_age
    gain_a = a**2-b**2-2*jp.second_min*(a-b)
    gain_b = a**2-b**2-2*jp.second_max*(a-b)
    jp["second_gain_low"] = np.minimum(gain_a,gain_b)
    jp["second_gain_high"] = np.maximum(gain_a,gain_b)
    train = pd.read_csv(OUT/"inputs/oak_table1.csv").dropna(subset=["pct1"])
    successes = (train.n*train.pct1/100).round()
    assert np.allclose((100*successes/train.n).round(1),train.pct1)
    for label, terms in [("env",["elevation","slope"]),("age",["age"]),("env_age",["elevation","slope","age"])]:
        prob = prior.predict(train,jp,successes/train.n,terms,weights=train.n)
        jp["first_prediction_"+label] = prob
        q = jp.first_season/jp.n
        jp["first_brier_"+label] = q*(1-prob)**2+(1-q)*prob**2
    jp.to_csv(OUT/"oak_followup.csv",index=False)
    # Transfer of sprout persistence only. Pool older Japanese donor stands, no second-site fitting.
    older = jp[jp.age.ge(60)]
    donor = older.alive_sprout.sum()/older.first_season.sum()
    tama = pd.DataFrame([{"age_since_previous_cut":64,"all":30,"ever":11,
                         "first_autumn_alive":6,"second_autumn_alive":2,
                         "donor_persistence":donor,"observed_persistence":2/6,
                         "predicted_count":6*donor}])
    tama.to_csv(OUT/"oak_tama.csv",index=False)
    sp = pd.DataFrame({"age_group":["<100","100–150","150–200",">200"],
                       "n":[2,15,3,1],"sprouted_third":[1,13,2,1]})
    assert sp.n.sum()==21 and sp.sprouted_third.sum()==17
    sp.to_csv(OUT/"holm_oak.csv",index=False)


if __name__=="__main__":
    plants = two_visits()
    counts(plants)
    compare(plants)
    adult_data()
