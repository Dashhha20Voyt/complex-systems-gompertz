"""Rebuild panel.csv.gz in the original project from the public, hash-checked inputs."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"drido-markers"))
import markers as mk


def main():
    weights,info=mk.source_tables()
    weights=weights[weights.age.ge(180)].sort_values(["MouseID","age"]).copy()
    weights["peak"]=weights.groupby("MouseID").weight.cummax()
    visits=[]
    for day in [450,600,750,900]:
        for mouse,g in weights[weights.age.between(day-42,day)].groupby("MouseID"):
            if len(g)<3 or g.age.max()<day-14 or g.age.max()-g.age.min()<28: continue
            days=g.age.to_numpy(dtype=float)
            time=days-days.mean()
            slope=30*(time@g.weight.to_numpy())/(time@time)
            visits.append((mouse,day,g.weight.iloc[-1]/g.peak.iloc[-1],slope))
    d=pd.DataFrame(visits,columns=["MouseID","landmark","ratio","rate"]).merge(
        info[["MouseID","Cohort","Diet","SurvDays","Died","COE"]],on="MouseID",validate="m:1")
    d["days"]=d.SurvDays-d.landmark
    d["event"]=d.Died & d.COE.ne("Missing (MSG)")
    d=d.loc[d.days.gt(0),["MouseID","Diet","Cohort","landmark","days","event","ratio","rate"]]
    wide=mk.source()
    for label,domain,trait in [("fi","Frailty","Frailty"),("temp","Frailty","Temperature"),
                              ("rdw","CBC","RDWcv"),("hb","CBC","Hgb"),
                              ("nlr","CBC","NLR"),("plt","CBC","NumPlt")]:
        v=mk.visits(wide,domain,trait)
        parts=[]
        for age,g in d.groupby("landmark"):
            prior=v[v.measured<=age].drop_duplicates("MouseID",keep="last").set_index("MouseID")
            parts.append(g.join(prior.rename(columns={"value":label,"measured":label+"_day"}),on="MouseID"))
        d=pd.concat(parts,ignore_index=True)
        assert d[label+"_day"].dropna().le(d.loc[d[label+"_day"].notna(),"landmark"]).all()
    d.to_csv(OUT/"panel.csv.gz",index=False)


if __name__=="__main__":
    main()
