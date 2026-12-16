"""Window sensitivity, using only clinical measurements to estimate speeds."""
from pathlib import Path
import sys
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "drido-markers"))
import markers


def paired_slopes(visits, last):
    keys = ["Diet", "Cohort", "HID", "MouseID"]
    pairs = (visits[visits.measured.between(300, last)].sort_values("measured")
             .groupby(keys, observed=True).agg(a=("measured", "first"), b=("measured", "last"),
                                              x=("value", "first"), y=("value", "last")).reset_index())
    pairs = pairs[pairs.a < pairs.b].copy()
    pairs["rate"] = (pairs.y - pairs.x) / (pairs.b - pairs.a)
    return pairs


def main():
    wide = markers.source()
    visits = markers.visits(wide, "Frailty", "Frailty").merge(
        wide[["MouseID", "Diet", "Cohort", "HID"]], on="MouseID", validate="many_to_one")
    early, extended = [paired_slopes(visits, last) for last in [600, 750]]
    common = set(early.MouseID) & set(extended.loc[extended.b > 600, "MouseID"])
    results = []
    for label, p in [("early", early), ("wide", extended), ("early_matched", early[early.MouseID.isin(common)]),
                     ("wide_matched", extended[extended.MouseID.isin(common)])]:
        r = (p.groupby(["Diet", "Cohort", "HID"], observed=True).rate.mean()
             .groupby(["Diet", "Cohort"], observed=True).mean().unstack(0))
        mean = r.mean()
        for diet in mean.index:
            mask = p.Diet == diet
            result = dict(sample=label, diet=diet, mice=int(mask.sum()), cohorts=int(r[diet].count()),
                          median_first=p.loc[mask, "a"].median(), median_last=p.loc[mask, "b"].median(),
                          slope_per100=100*mean[diet], c=mean[diet]/mean["AL"])
            results.append(result)
    table = pd.DataFrame(results)
    table.to_csv(OUT / "frailty_windows.csv", index=False)
    print(table.pivot(index="diet", columns="sample", values="c").round(3).to_string())
    print(table.groupby("sample").mice.sum().to_string())


if __name__ == "__main__":
    main()
