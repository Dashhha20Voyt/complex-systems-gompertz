"""Leave out the whole germination cohort. Compare donor cohorts of identical age
at the same site one calendar year apart. Requires NumPy, pandas and SciPy.
Input: Richardson et al., Figshare 23808870.v1, data.csv, ID 41774313.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "heldout"
OUT.mkdir(exist_ok=True)
assert hashlib.md5((ROOT/"data.csv").read_bytes()).hexdigest() == "f2d7ac23dc459e0ceabbbbec4c90bb58"
raw = pd.read_csv(ROOT/"data.csv")
assert not raw.duplicated(["slingCd", "year"]).any()
assert raw.groupby("slingCd")[["site", "slingYr"]].nunique().eq(1).all().all()
assert set(raw.newLD.unique()) == {0, 1}
raw["age"] = raw.year-raw.slingYr
wide = raw.pivot(index=["site","slingYr","slingCd"], columns="age", values="newLD")
assert wide[[0,1,2,3]].notna().all().all()
assert not wide.diff(axis=1).gt(0).any().any()
fixed = wide.loc[wide[0].eq(1)]
pieces = []
for age in range(1, raw.age.max()+1):
    alive = fixed.loc[fixed[age-1].eq(1) & fixed[age].notna(), age].rename("surv").reset_index()
    alive["year"] = alive.slingYr+age
    alive["age"] = age
    pieces.append(alive)
trans = pd.concat(pieces, ignore_index=True)
grid = np.linspace(-5,5,501)


def paired_cells(donors, end_year, allowed):
    data = donors.loc[donors.year.isin([end_year-1,end_year]) & donors.site.isin(allowed)]
    cells = data.groupby(["site","age","year"]).surv.agg(["sum","size"])
    prev = cells.xs(end_year-1, level="year") if end_year-1 in data.year.values else None
    if prev is None or end_year not in data.year.values:
        return pd.DataFrame()
    return prev.join(cells.xs(end_year,level="year"), how="inner", lsuffix="0",rsuffix="1")


def profile_by_site(cells, sites):
    # Each site-by-age stratum has its own nuisance integrated hazard h.
    # Profile h out from two binomial likelihoods, with hazards h and h*ratio.
    ll = np.zeros((len(sites),len(grid)))
    ratio = np.exp(grid)
    for (site,_), c in cells.iterrows():
        s0,s1 = c["sum0"],c["sum1"]
        d0,d1 = c["size0"]-s0,c["size1"]-s1
        if s0+s1==0 or d0+d1==0:
            continue
        low=np.zeros_like(grid)
        high=100/np.minimum(1,ratio)
        for _ in range(45):
            mid=(low+high)/2
            slope = (d0/np.expm1(np.minimum(mid,700))-s0
                     +ratio*(d1/np.expm1(np.minimum(ratio*mid,700))-s1))
            low,high=np.where(slope>0,mid,low),np.where(slope>0,high,mid)
        h=(low+high)/2
        ll[sites.index(site)] += (d0*np.log(-np.expm1(-h))-s0*h
                                 +d1*np.log(-np.expm1(-ratio*h))-s1*ratio*h)
    return ll


def ratio_estimates(loglik):
    """Interpolate interior maxima. Return NaN when the grid has no interior maximum."""
    i = loglik.argmax(axis=1)
    ok = (i>0)&(i<len(grid)-1)&(np.ptp(loglik,axis=1)>1e-8)
    z=np.full(len(i),np.nan)
    rows=np.flatnonzero(ok)
    m=i[ok]
    a,b,c=loglik[rows,m-1],loglik[rows,m],loglik[rows,m+1]
    z[ok]=np.exp(grid[m]+(grid[1]-grid[0])*.5*(a-c)/(a-2*b+c))
    return z


def full_bounds(s1,s2,k21,k32):
    # S(j) = E[X**t_j]; t1=1, t2=1+k21, t3=t2+k21*k32.
    # Extremal measures have support {0,x} and {x,1}, respectively.
    v=1+k21
    w=v+k21*k32
    if s2 < s1**v-1e-12:
        return np.nan,np.nan
    if s1 in (0,1) or np.isclose(s1,s2,atol=1e-12,rtol=0):
        return s2,s2
    goal=(1-s2)/(1-s1)
    def chord(x,p):
        if x==1: return p
        if x==0: return 1.
        return np.expm1(p*np.log(x))/np.expm1(np.log(x))
    x=brentq(lambda x:chord(x,v)-goal,0.,1.)
    return s1*(s2/s1)**(1+k32),1-(1-s1)*chord(x,w)


all_pairs=[]
partial=[]
full=[]
site_checks=[]
rng=np.random.default_rng(20261215)
for year in sorted(fixed.index.get_level_values("slingYr").unique()):
    target=fixed.xs(year,level="slingYr")
    counts=target.groupby("site")[[0,1,2,3]].sum()
    donors=trans.loc[trans.slingYr.ne(year) & trans.year.le(year+3)]
    pairs=[paired_cells(donors,year+j,counts.index) for j in (2,3)]
    for j,cells in zip([2,3],pairs):
        if len(cells):
            all_pairs.append(cells.reset_index().assign(heldout=year,end_year=year+j))
    later=pairs[1]
    sites=sorted(set(later.index.get_level_values("site")))
    n=counts.loc[sites].to_numpy()
    ll=profile_by_site(later,sites)
    k=ratio_estimates(ll.sum(axis=0,keepdims=True))[0]
    n0,n1,n2,n3=n.sum(axis=0)
    # Among the survivors of autumn 1, use only their second-year survival
    # and independent exposure ratio. Jensen bounds the third-year mortality.
    cap=1-(n2/n1)**k
    observed=1-n3/n2
    weights=rng.multinomial(len(sites),np.ones(len(sites))/len(sites),size=20000)
    kb=ratio_estimates(weights@ll)
    # Exact separation in reweighted matched strata: a finite common multiplier
    # needs discordance in both directions. Keep one-sided limits in the bootstrap.
    direction=later.assign(up=(later.sum0.gt(0) & (later.size1-later.sum1).gt(0)),
                           down=(later.sum1.gt(0) & (later.size0-later.sum0).gt(0)))
    support=weights@direction.groupby("site")[["up","down"]].sum().loc[sites].to_numpy(dtype=int)
    kb[(support[:,0]==0)&(support[:,1]>0)]=0.
    kb[(support[:,0]>0)&(support[:,1]==0)]=np.inf
    _,b1,b2,b3=(weights@n).T
    with np.errstate(divide="ignore", invalid="ignore"):
        diff=(1-b3/b2)-(1-(b2/b1)**kb)
    valid=np.isfinite(diff)
    for omit in sites:
        keep=[i for i,s in enumerate(sites) if s!=omit]
        ko=ratio_estimates(ll[keep].sum(axis=0,keepdims=True))[0]
        _,a,b,c=n[keep].sum(axis=0)
        site_checks.append(dict(cohort=year,omitted=omit,ratio=ko,
                                excess=(b/a)**ko-c/b if b>0 else np.nan))
    qlo,qhi=np.quantile(diff[valid],[.025,.975])
    klo,khi=np.quantile(kb[~np.isnan(kb)],[.025,.975],method="inverted_cdf")
    partial.append(dict(cohort=year,sites=len(sites),site_age_pairs=len(later),
                        ref_n2=later.size0.sum(),ref_deaths2=(later.size0-later.sum0).sum(),
                        ref_n3=later.size1.sum(),ref_deaths3=(later.size1-later.sum1).sum(),
                        n0=n0,n1=n1,n2=n2,n3=n3,k32=k,k32_lo=klo,k32_hi=khi,
                        cap=cap,observed=observed,excess=observed-cap,
                        excess_lo=qlo,excess_hi=qhi,valid_boot=valid.sum()))
    if pairs[0].empty:
        full.append(dict(cohort=year,status="no matched donors for first change"))
        continue
    common=sorted(set(pairs[0].index.get_level_values("site")) & set(sites))
    if not common:
        full.append(dict(cohort=year,status="no common sites"))
        continue
    k1,k2=[ratio_estimates(profile_by_site(c[c.index.get_level_values("site").isin(common)],common)
                           .sum(axis=0,keepdims=True))[0] for c in pairs]
    c0,c1,c2,c3=counts.loc[common].sum().to_numpy()
    lo,hi=full_bounds(c1/c0,c2/c0,k1,k2)
    full.append(dict(cohort=year,sites=len(common),n0=c0,n1=c1,n2=c2,n3=c3,
                     k21=k1,k32=k2,status="first two incompatible" if np.isnan(lo) else "forecast",
                     lower=lo,upper=hi,observed=c3/c0))

for name,rows in [("conditional",partial),("three_years",full),("leave_site_out",site_checks)]:
    pd.DataFrame(rows).to_csv(OUT/f"{name}.csv",index=False)
pd.concat(all_pairs,ignore_index=True).to_csv(OUT/"donor_counts.csv",index=False)
print(pd.DataFrame(partial).round(3).to_string(index=False))
print(pd.DataFrame(full).round(3).to_string(index=False))
