"""Recompute the primary incidences, endpoints and held-out predictions."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else root/"light.csv"
if not source.exists():
    source = root.parent/"coral-reserve-law"/"light.csv"
key = ["expt","tank","disc","ind"]
x = pd.read_csv(source).query("dose == 124").sort_values(key+["age"])
bad = (x.alive.ne((x.n>0).astype(int)) | (x.groupby(key).alive.diff()>0)
       | ((x.age==1) & (x.alive==0)))
x = x[~bad.groupby([x[k] for k in key]).transform("max")].copy()
g = x.groupby(key)
x["prev"] = g.n.shift()
x["prior_age"] = g.age.shift()
x["next_age"] = g.age.shift(-1)
x["next_alive"] = g.alive.shift(-1)
x["next_n"] = g.n.shift(-1)
x["gap"] = (x.age>1) & (x.prior_age!=x.age-1)
x = x[x.groupby(key).gap.cumsum()==0].copy()
x["drop"] = (x.n<x.prev) & (x.n>0)
x["num_drops"] = x.groupby(key)["drop"].cumsum()
x = x[(x.alive==1)&(x.next_age==x.age+1)].copy()
x["history"] = np.select([(x.num_drops==1)&x["drop"],x.num_drops>0],["new","past"],default="none")
x["death"] = 1-x.next_alive
x["first_loss"] = (x.num_drops==0)&(x.next_n<x.n)&(x.next_alive==1)
risk = x[(x.n>=2)&(x.num_drops==0)].groupby("age").agg(
    at_risk=("n","size"), deaths=("death","sum"), first_losses=("first_loss","sum"))
np.testing.assert_equal(risk.to_numpy(),pd.read_csv(root/"incidence.csv").set_index("age").to_numpy())
e = x[(x.age>1)&(x.history!="past")].copy()
p = pd.read_csv(root/"predictions.csv")
j = p.merge(e[key+["age","death","history"]],on=key+["age"],suffixes=("","_raw"),validate="one_to_one")
assert len(e)==len(p)==len(j) and (j.death==j.death_raw).all() and (j.history==j.history_raw).all()
e["bin"] = e.n.clip(upper=3)
for row in p[["tank","age","expt","climate","size_bin","history","base","p5"]].drop_duplicates().itertuples():
    group = e[(e.tank!=row.tank)&(e.expt==row.expt)&(e.age==row.age)&(e.climate==row.climate)]
    sizes = group[group.bin==row.size_bin]
    same = sizes[sizes.history==row.history]
    base_group = sizes if len(sizes) else group
    base = (base_group.death.sum()+.5)/(len(base_group)+1)
    np.testing.assert_allclose([row.base,row.p5],[base,(same.death.sum()+base*5)/(len(same)+5)])
for age in [0,2,3]:
    sub=p[p.age==age] if age else p
    paired=[]
    for _, cell in sub.groupby(["expt","tank","age","n"]):
        a = cell[cell.history=="new"].death
        b = cell[cell.history=="none"].death
        if len(a) and len(b):
            paired.append((a.mean()-b.mean(),1/(1/len(a)+1/len(b))))
    effect,weights=np.asarray(paired).T
    table=pd.read_csv(root/"matched.csv").query("analysis=='primary' and restriction=='all'").set_index("age")
    np.testing.assert_allclose(np.average(effect,weights=weights), table.at[age,"estimate"])
print("Verified from raw control-light observations: incidence, history, all held-out predictions (weight 5), matched differences.")
