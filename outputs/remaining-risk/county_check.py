"""Exploratory spatial replication: hold out entire counties within each state."""
import pandas as pd
from cohorts import OUT, arm
from evaluate import evaluate

if __name__ == "__main__":
    d = pd.read_csv(OUT/"cohorts.csv.gz")
    d = d[d.species.ne("Mus musculus")].copy()
    d["county"] = d.unit.map(lambda s: "-".join(s.split("-")[i] for i in [0,2]))
    d["arm"] = d.county.map(lambda s: arm("county|"+s))
    assert d.groupby("county").arm.nunique().max()==1
    _, bounds, regimes = evaluate(d)
    stats = d.groupby(["species","environment","arm"]).agg(counties=("county","nunique"),
                                                            plots=("unit","nunique"))
    stats.to_csv(OUT/"county_sizes.csv")
    bounds.to_csv(OUT/"county_contrasts.csv",index=False)
    regimes.to_csv(OUT/"county_classes.csv",index=False)
    print(d.groupby("arm").county.nunique().to_dict())
    print(regimes[regimes.quantity=="predicted"][["environment","id2","ci2"]].to_string(index=False))
