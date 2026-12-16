"""Exploratory external-to-individual forecast. Run with pandas and openpyxl."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv) > 1 else out.parents[1] / "work/foley-reserve-new/source.xlsx"
def read_sheet(number, columns):
    data = pd.read_excel(source, sheet_name=f"Supp_Data_{number}", usecols=columns)
    return data.loc[data.Species.eq("Hecale")].drop(columns="Species").copy()

# Outcome columns are opened only after writing predictions.
births = read_sheet(6, ["Species", "ID", "Diet", "Eclosed"])
weight = read_sheet(7, ["Species", "ID", "Date", "Age_weeks", "Weight"])
force = read_sheet(8, ["Species", "ID", "Date", "Age_weeks", "Max_GS"])
keys = ["ID", "Age_weeks", "Date"]
live = force.merge(weight, on=keys, validate="one_to_one").dropna(subset=["Weight","Max_GS"])
live = live.merge(births, on="ID", validate="many_to_one")
live["age"] = (live.Date-live.Eclosed).dt.days
live["margin"] = live.Max_GS-live.Weight  # grams force expressed as equivalent mass
first = live.loc[live.Age_weeks.eq(1) & live.age.between(5, 9)].copy()
third = live.loc[live.Age_weeks.eq(3)].copy()
assert not first.ID.duplicated().any() and not third.ID.duplicated().any()
predictions, training = [], []
for diet, cohort in births.groupby("Diet"):
    # One calendar cutoff after both diets have completed early paired visits.
    # The initial median-birth split had no eligible donors for one diet.
    split = pd.Timestamp("2022-06-01")
    young = first.loc[first.Diet.eq(diet) & (first.Eclosed < split)]
    target = first.loc[first.Diet.eq(diet) & (first.Eclosed >= split)]
    paired = young.merge(third[["ID", "Date", "margin"]], on="ID", suffixes=("_1","_3"))
    paired = paired.loc[(paired.Date_3 < split) & (paired.Date_3 > paired.Date_1)].copy()
    paired["slope"] = (paired.margin_3-paired.margin_1)/(paired.Date_3-paired.Date_1).dt.days
    assert len(paired) and len(target) and set(paired.ID).isdisjoint(target.ID)
    training.append(paired[["ID","Diet","margin_1","margin_3","Date_1","Date_3","slope"]])
    for row in target.itertuples():
        for day in range(1,43):
            # First crossing under each donor slope on [0,day].
            survival = ((row.margin > 0) & (row.margin+day*paired.slope > 0)).mean()
            predictions.append([row.ID,diet,row.age,row.margin,day,survival])
pred = pd.DataFrame(predictions, columns=["ID","Diet","landmark_age","margin","day","pred"])
pred.to_csv(out/"butterfly_predictions.csv",index=False)
pd.concat(training).to_csv(out/"butterfly_training.csv",index=False)
outcome = read_sheet(6, ["Species","ID","Age","Status"])
data = pred.merge(outcome, on="ID",validate="many_to_one")
data["time"] = data.Age-data.landmark_age
assert (data.time >= 0).all() and set(data.Status) <= {0,1}
result = []
for (diet, day), g in data.groupby(["Diet","day"]):
    lost = (g.Status.eq(0) & (g.time < day)).sum()
    dead = (g.Status.eq(1) & (g.time <= day)).sum()
    n = len(g)
    result.append([diet,day,n,dead,lost,g.pred.mean(),1-(dead+lost)/n,1-dead/n])
score = pd.DataFrame(result,columns=["diet","day","n","confirmed_deaths","earlier_censors","pred","observed_lower","observed_upper"])
score.to_csv(out/"butterfly_check.csv",index=False)
print(pd.concat(training).groupby("Diet").slope.agg(["size","median"]).to_string())
print(score.loc[score.day.isin([14,28,42])].to_string(index=False))
