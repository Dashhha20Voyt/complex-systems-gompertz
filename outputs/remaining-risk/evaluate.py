"""Fit-free transfer of cause-specific 365-day risks to distinct animals or plots."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
AGES = [(0,1),(1,2),(0,2)]
ENDPOINTS = {"focus": ("focus_lo","focus_hi"), "other": ("other_lo","other_hi"),
             "total": ("certain_dead","possible_dead")}


def rate(d, endpoint, tails):
    n = len(d)
    if not n:
        return (np.nan,)*4
    l,h = (int(d[k].sum()) for k in ENDPOINTS[endpoint])
    a = .05/tails
    lower = 0. if l == 0 else beta.ppf(a, l, n-l+1)
    upper = 1. if h == n else beta.ppf(1-a, h+1, n-h)
    return np.array([l/n,h/n,lower,upper])


def direction(low,high,eps):
    if low > eps:
        return "up"
    if high < -eps:
        return "down"
    if low >= -eps and high <= eps:
        return "flat"
    return "undetermined"


def classify(a,b):
    return a if a==b else "undetermined"


def evaluate(data):
    age_rows, contrasts, regimes = [], [], []
    for (sp,env),g in data.groupby(["species","environment"]):
        sizes = g.groupby(["arm","age"]).size()
        estimates = {}
        for age in range(3):
            x = g[g.age.eq(age)]
            src = x[x.arm.eq("A")]
            bg = x[x.arm.eq("B")]
            test = x[x.arm.eq("V")]
            f = rate(src,"focus",12)
            r = rate(bg,"other",12)
            estimates[age] = dict(focus=f, other=rate(bg,"other",6), predicted=np.minimum(1,f+r),
                                  validation=rate(test,"total",6), validation_other=rate(test,"other",6),
                                  baseline=rate(x[x.arm.ne("V")],"total",6))
            for name,val in estimates[age].items():
                age_rows.append(dict(species=sp,environment=env,age=age,quantity=name,
                                     n_A=len(src),n_B=len(bg),n_V=len(test),
                                     lo=val[0],hi=val[1],ci_lo=val[2],ci_hi=val[3]))
        for name in estimates[0]:
            decisions = {}
            for young,old in AGES:
                v,w=estimates[young][name],estimates[old][name]
                bound = (w[0]-v[1],w[1]-v[0])
                ci = (w[2]-v[3],w[3]-v[2])
                ok = all(sizes.get((arm,a),0)>=10 for a in [young,old] for arm in "ABV")
                row = dict(species=sp,environment=env,quantity=name,start=young,end=old,supported=ok,
                           lo=bound[0],hi=bound[1],ci_lo=ci[0],ci_hi=ci[1])
                for eps in [.01,.02,.05]:
                    for method,interval in [("id",bound),("ci",ci)]:
                        col=method+str(round(100*eps))
                        dec = direction(*interval,eps) if ok else "insufficient"
                        row[col]=dec
                        decisions[young,old,col]=dec
                contrasts.append(row)
            reg=dict(species=sp,environment=env,quantity=name)
            for label in ["id1","ci1","id2","ci2","id5","ci5"]:
                reg[label]=classify(decisions[0,1,label],decisions[1,2,label])
            regimes.append(reg)
    return pd.DataFrame(age_rows),pd.DataFrame(contrasts),pd.DataFrame(regimes)


if __name__=="__main__":
    data=pd.read_csv(OUT/"cohorts.csv.gz")
    ages,contrasts,regimes=evaluate(data)
    for table,file in [(ages,"risks"),(contrasts,"contrasts"),(regimes,"classes")]:
        table.to_csv(OUT/(file+".csv"),index=False)
    print(regimes[regimes.quantity.isin(["predicted","validation","baseline"])].pivot(
        index=["species","environment"],columns="quantity",values=["id2","ci2"]).to_string())
    print(contrasts.query("start == 0 and end == 2 and quantity == 'other'")[
        ["species","environment","supported","lo","hi","ci_lo","ci_hi"]].round(3).to_string(index=False))
