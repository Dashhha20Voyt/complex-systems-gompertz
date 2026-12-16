"""Reproduce the two retrospective analyses from project root, python check.py."""
from pathlib import Path
from itertools import product
import hashlib
import importlib.util
import pandas as pd
from scipy.stats import binomtest

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
spec = importlib.util.spec_from_file_location("landmark", OUT.parent / "reserve-location-time" / "check.py")
landmark = importlib.util.module_from_spec(spec)
spec.loader.exec_module(landmark)
YEARS = (1993, 1994, 1995)
FOLIAR = ["basp", "trsp", "brsp"]
FUNCTION = ["crown", *FOLIAR, "episode"]
ENV = ["strip", "can_90"]
FIELDS = ["survival", "recovery"]


def save(name, table):
    table.to_csv(OUT / name, index=False, float_format="%.8g")


def forest():
    base = ROOT / "work/replacement-test"
    years = pd.read_csv(base / "hf002-02-experiment.csv", encoding="latin1", low_memory=False)
    injuries = pd.read_csv(base / "hf002-03-damage-exp.csv", encoding="latin1", low_memory=False)
    years["level"] = landmark.crown(years.leaf)
    for column in FOLIAR:
        years[column] = landmark.sprout(years[column])
    by_year = {y: frame.set_index("tree") for y, frame in years.groupby("year")}
    pop, _ = landmark.trees()
    pop = pop[pop.species.isin(["ACRU", "QURU"]) & pop.episode.ne("none")].copy()
    pop["secondary_injury"] = injuries[injuries.year.eq(1990)].set_index("tree").sec_dam_90
    still_alive = pd.Series(True, index=pop.index)
    recovered = pd.Series(False, index=pop.index)
    for year in YEARS:
        visit = by_year[year].loc[pop.index]
        assert visit[["level", "cond", *FOLIAR]].notna().all().all()
        death = visit.cond.eq("D") & visit.level.eq(0) & ~visit[FOLIAR].any(axis=1)
        still_alive &= ~death
        recovered |= still_alive & visit.level.ge(3)
        pop[f"survival_{year}"] = still_alive.astype(int)
        pop[f"recovery_{year}"] = recovered.astype(int)
    revisit = pd.Series(False, index=pop.index)
    for year in (*YEARS, 1996, 1997):
        y = by_year[year].loc[pop.index]
        green = y.level.gt(0).fillna(False) | y[FOLIAR].eq(True).any(axis=1)
        if year > YEARS[0]:
            prior = min(year - 1, YEARS[-1])
            revisit |= pop[f"survival_{prior}"].eq(0) & green
    pop["green_after_event_by_1997"] = revisit
    # Later leaves or sprouts of this registered individual certify that it
    # was alive at an earlier date (assuming identity of the tagged tree).
    # Absence of all recorded green signals cannot establish root death.
    ever_green = pd.Series(False, index=pop.index)
    for year in (1997,1996,1995,1994,1993):
        y = by_year[year].loc[pop.index]
        ever_green |= y.level.gt(0).fillna(False) | y[FOLIAR].eq(True).any(axis=1)
        if year in YEARS:
            pop[f"confirmed_alive_{year}"] = ever_green.astype(int)
    columns = ["id", "species", "arm", "secondary_injury", *ENV, *FUNCTION,
               *[f"{f}_{y}" for f, y in product([*FIELDS,"confirmed_alive"], YEARS)],
               "green_after_event_by_1997"]
    save("tree_landmarks.csv", pop[columns])
    return pop


def matched_maples(source):
    cols = ENV + FUNCTION
    keys = list(source.dropna(subset=cols).groupby(cols, sort=False).groups)
    pairs = []
    for key in keys:
        group = source
        for field, value in zip(cols,key):
            group = group[group[field].eq(value)]
        arms = []
        for arm in ["A", "B"]:
            g = group[group.arm.eq(arm)]
            arms.append(sorted(g.index, key=lambda i: hashlib.sha256(str(i).encode()).hexdigest()))
        pairs.extend(zip(*arms))
    save("tree_pairs.csv", pd.DataFrame(pairs, columns=["root_tree", "stem_tree"]))
    records = []
    for field, year in product(FIELDS, YEARS):
        col = f"{field}_{year}"
        vals = [(int(source.at[a,col]), int(source.at[b,col])) for a,b in pairs]
        n = len(vals)
        a = sum(x for x,y in vals)
        b = sum(y for x,y in vals)
        ab = sum(x>y for x,y in vals)
        ba = sum(x<y for x,y in vals)
        l1,h1 = landmark.cp(n,ab)
        l2,h2 = landmark.cp(n,ba)
        span = landmark.all_matchings(source, cols, col)
        assert span["pairs"] == n
        records.append(dict(year=year, outcome=field, pairs=n, root_events=a, stem_events=b,
                            root_minus_stem=(a-b)/n, lo95=l1-h2, hi95=h1-l2,
                            all_match_min=span["min_difference"], all_match_max=span["max_difference"]))
    save("maple_matched.csv", pd.DataFrame(records))


def transfer(source, target):
    preds = []
    model_ids = {}
    for rule, keys in [("pooled_locations", ENV+FUNCTION), ("same_location", ENV+FUNCTION+["arm"])]:
        groups = dict(tuple(source.groupby(keys, sort=False)))
        available = []
        for i, row in target.iterrows():
            group = groups.get(tuple(row[key] for key in keys))
            if group is None:
                continue
            available.append(i)
            for f,y in product([*FIELDS,"confirmed_alive"],YEARS):
                col = f"{f}_{y}"
                preds.append(dict(rule=rule, tree=i, year=y, outcome=f, source_n=len(group),
                                  source_ids="/".join(map(str,group.index)),pred=group[col].mean(),
                                  observed=row[col]))
        model_ids[rule] = set(available)
    indiv = pd.DataFrame(preds)
    save("oak_predictions.csv", indiv)
    records = []
    for rule, subset in indiv.groupby("rule"):
        for scope, rows in [("own_support",subset),
                            ("common_support",subset[subset.tree.isin(set.intersection(*model_ids.values()))])]:
            for (f,y), part in rows.groupby(["outcome","year"]):
                total = len(target)
                successes = int(part.observed.sum())
                obs = successes/len(part)
                predicted = part.pred.mean()
                low_all = part.pred.sum()/total
                high_all = (part.pred.sum() + total - len(part))/total
                # This interval is for the target count proportion alone, assumes
                # independent trees. It does not include uncertainty of the source.
                ci = binomtest(successes,len(part)).proportion_ci(confidence_level=.95)
                records.append(dict(rule=rule,scope=scope,year=y,outcome=f,supported=len(part),
                                    eligible=total,distinct_source_trees=len(set("/".join(part.source_ids).split("/"))),
                                    pred=predicted,observed=obs,count=successes,obs_lo95=ci.low,
                                    obs_hi95=ci.high,error=predicted-obs,all_pred_low=low_all,
                                    all_pred_high=high_all,all_observed=target[f"{f}_{y}"].mean()))
    save("oak_transfer.csv", pd.DataFrame(records))


def holothurians():
    src = pd.DataFrame([
        ("tubulosa","A",10,8,45,52.5,60), ("tubulosa","P",10,9,50,55,60),
        ("polii","A",10,7,50,60,70), ("polii","P",10,8,47,56,65)],
        columns=["species","half","n","alive","recovery_min","recovery_mean","recovery_max"])
    save("holothuria_table1.csv",src)
    # Pair concordance is unpublished. Enumerate all same-parent two-way tables.
    pairs = []
    for s, g in src.groupby("species"):
        a, p = g.alive.tolist()
        n = 10
        for both in range(max(0,a+p-n),min(a,p)+1):
            only_a, only_p = a-both,p-both
            l1,h1 = landmark.cp(n,only_a)
            l2,h2 = landmark.cp(n,only_p)
            pairs.append(dict(species=s,both=both,only_a=only_a,only_p=only_p,
                              neither=n-a-p+both,rd=(a-p)/n,lo95=l1-h2,hi95=h1-l2,
                              mcnemar_exact=binomtest(only_a,only_a+only_p,.5).pvalue))
    save("holothuria_pair_bounds.csv", pd.DataFrame(pairs))
    prediction = []
    source = src[src.species.eq("tubulosa")]
    pooled = source.alive.sum() / source.n.sum()
    for h in ["A","P"]:
        q = src[src.half.eq(h)].set_index("species")
        for day in range(46):
            for name, s in [("pooled_locations",pooled),("same_location",q.at["tubulosa","alive"]/10)]:
                target = q.at["polii","alive"]/10
                def band(surv, first, last):
                    return (1.,1.) if day<first else ((surv,1.) if day<last else (surv,surv))
                lo, hi = band(s,3,5)
                obslo, obshi = band(target,3,5)
                # Conservative timing sensitivity: first symptoms/deaths at 3-5 d
                # plus up to six days to death. Only the timing assumption changes.
                slowlo,slowhi = band(s,3,11)
                slo,shi = band(target,3,11)
                prediction.append(dict(half=h,day=day,rule=name,pred_low=lo,pred_high=hi,
                                       obs_low=obslo,obs_high=obshi,sensitivity_pred_low=slowlo,
                                       sensitivity_pred_high=slowhi,sensitivity_obs_low=slo,
                                       sensitivity_obs_high=shi))
    save("holothuria_transfer.csv",pd.DataFrame(prediction))


if __name__ == "__main__":
    d = forest()
    source,target = d[d.species.eq("ACRU")],d[d.species.eq("QURU")]
    matched_maples(source)
    transfer(source,target)
    holothurians()
