"""Cohort accounting for Zanco et al., DOI 10.26180/28470362.

Usage: python check.py SOURCE_DIRECTORY
SOURCE_DIRECTORY contains lifespan.csv and phenotype.csv, the Figshare files
52581920 and 53365697 respectively. No parameters are estimated from deaths.
"""
import sys
from pathlib import Path
import pandas as pd

source = Path(sys.argv[1])
out = Path(__file__).resolve().parent
visits = pd.read_csv(source / "lifespan.csv")
visits = visits[visits.UniqueName.str.endswith("_smurf")].copy()
visits["date"] = pd.to_datetime(visits.CensusTime, format="mixed").dt.normalize()
signals = pd.read_csv(source / "phenotype.csv")
signals["signal_date"] = pd.to_datetime(signals["date of smurf"],format="%d/%m/%Y")
assert signals.smurf.eq(1).all()
assert not visits.duplicated(["Chamber","date"]).any()
start = visits.loc[visits.AgeH.ge(12*24),"date"].min()
baseline = visits[visits.date.eq(start)]
assert len(baseline) == 30
assert set(signals.vial) <= set(baseline.Chamber)
assert signals.signal_date.min() >= start
rows=[]
for horizon in (14,28,42):
    stop = start + pd.Timedelta(days=horizon)
    for _,v in baseline.iterrows():
        censuses = visits[visits.Chamber.eq(v.Chamber)].sort_values("date")
        within = censuses[censuses.date.gt(start) & censuses.date.le(stop)]
        assert censuses.date.max()>=stop or censuses.N.iloc[-1]==0
        positive = signals[signals.vial.eq(v.Chamber)]
        assert positive.chol.eq(v["Cholesterol (g/l)"]).all()
        # Include every observed onset through the horizon, even those on
        # the initial visit. Each could account for at most one later death.
        markers = int(positive.signal_date.le(stop).sum())
        # At a fixed horizon the original census records sometimes contain a
        # subsequent correction. Reconcile cumulative deaths with the live
        # counts and censoring, and use the smaller count for a lower bound.
        live = censuses.loc[censuses.date.le(stop),"N"].iloc[-1]
        deaths = int(min(within.Deaths.sum(), v.N-live-within.Censored.sum()))
        assert 0<=deaths<=v.N
        rows.append([v["Cholesterol (g/l)"],v.Chamber,horizon,int(v.N),deaths,
                     int(within.Censored.sum()),markers,max(0,deaths-markers)])
df=pd.DataFrame(rows,columns=["chol_g_l","vial","days","at_risk","deaths_lower",
                              "censored","signals","bypass_lower"])
df.to_csv(out/"vials.csv",index=False)
res=df.groupby(["chol_g_l","days"])[["at_risk","deaths_lower","censored","signals","bypass_lower"]].sum()
res["bypass_lower_fraction"]=res.bypass_lower/res.at_risk
res.to_csv(out/"summary.csv")
print("Landmark",start.date())
print(res.to_string())
