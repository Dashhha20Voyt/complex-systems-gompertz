"""Retrospective diagnostic of constant state risks, conditional on the original split."""
from hashlib import sha256
import numpy as np
import pandas as pd
from scipy.stats import beta, hypergeom
from check import INPUTS, OUT, mice, plants
from absolute_risk import sample_risks

def exact(k, n, tail, upper):
    if not n:
        return float(upper)
    if upper:
        return beta.isf(tail,k+1,n-k) if k<n else 1.
    return beta.ppf(tail,k,n-k+1) if k else 0.

def state_ranges(train, nstates, tail=None):
    low, high = [], []
    for j in range(nstates):
        m = train.loc[train.s==j,"mask"].to_numpy()
        n = len(m)
        a = int((m==1).sum())
        b = int(((m&1)!=0).sum())
        if tail is None:
            low.append(a/n if n else 0.)
            high.append(b/n if n else 1.)
        else:
            low.append(exact(a,n,tail,False))
            high.append(exact(b,n,tail,True))
    return np.array(low), np.array(high)

def mix_at_anniversary(val, low, high):
    # Definitely dead no longer contribute. If survival is unknown, the
    # widest bounds allow them to survive, in the lowest/highest risk state.
    survivors = val[val["mask"]!=1]
    if survivors.empty:
        return (np.nan,np.nan)
    known = survivors.dest.ge(0)
    assert ((survivors.loc[known,"mask"] & 1)==0).all()
    indices = survivors.loc[known,"dest"].to_numpy(dtype=int)
    missing = (~known).sum()
    return ((low[indices].sum()+low.min()*missing)/len(survivors),
            (high[indices].sum()+high.max()*missing)/len(survivors))

def second_counts(masks):
    # All compatible denominators with the extrema of the second-year deaths.
    cnt = np.bincount(masks,minlength=8)
    n = len(masks)
    possible_first = cnt[[1,3,5,7]].sum()
    possible_second = cnt[[2,3,6,7]].sum()
    for f in range(cnt[1], min(possible_first,n-1)+1):
        extra = f-cnt[1]
        a = cnt[2]+max(0,cnt[3]-extra)
        b = possible_second-max(0,extra-cnt[5])
        yield n-f,a,b

def sample_second_ci(masks, tail):
    if np.all((masks&1)!=0):
        return (0.,1.)
    ns = list(second_counts(masks))
    return (min(exact(a,n,tail,False) for n,a,b in ns),
            max(exact(b,n,tail,True) for n,a,b in ns))

def outside_pvalues(train, k, masks):
    # To be above every state (or below every state), the corresponding
    # one-sided comparison must hold for EACH state. Maximize the p-value
    # over component states and admissible completions of missing records.
    if np.all((masks&1)!=0):
        return (1.,1.)
    above,below = 0.,0.
    for j in range(k):
        m = train.loc[train.s==j,"mask"].to_numpy()
        if not len(m):
            return (1.,1.)
        dmin = int((m==1).sum())
        dmax = int(((m&1)!=0).sum())
        for n,a,b in second_counts(masks):
            above=max(above,hypergeom.sf(a-1,n+len(m),a+dmax,n))
            below=max(below,hypergeom.cdf(b,n+len(m),b+dmin,n))
    return above,below

def holm(values):
    p=np.asarray(values,dtype=float)
    idx=np.argsort(p)
    adj=np.empty_like(p)
    adj[idx]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[idx]))
    return adj

def gap(left, right):
    if not np.isfinite([*left,*right]).all():
        return np.nan
    return max(0.,left[0]-right[1],right[0]-left[1])

def run(kind, label, start, train, val, k, tail=None):
    assert set(train.id).isdisjoint(val.id)
    m = val["mask"].to_numpy()
    obs = sample_risks(m)[1]
    lo,hi = state_ranges(train,k)
    free = (min(lo),max(hi))
    measured = mix_at_anniversary(val,lo,hi)
    row = dict(kind=kind,group=label,start=str(start),n_initial=len(val),
               n_certain_at_anniversary=int(((m&1)==0).sum()),
               n_measured=int((val.dest>=0).sum()),n_obs_min=float(obs[0]),n_obs_max=float(obs[1]),
               any_mix_lo=free[0],any_mix_hi=free[1],measured_lo=measured[0],measured_hi=measured[1],
               any_mix_gap=gap(free,obs),measured_gap=gap(measured,obs))
    if tail:
        l,h = state_ranges(train,k,tail)
        v = sample_second_ci(m,tail)
        row.update(any_mix_conf_lo=min(l),any_mix_conf_hi=max(h),obs_conf_lo=v[0],
                   obs_conf_hi=v[1],confidence_gap=gap((min(l),max(h)),v))
        row["p_above"],row["p_below"]=outside_pvalues(train,k,m)
    return row

def main():
    for path, digest in INPUTS.items():
        assert sha256(path.read_bytes()).hexdigest()==digest
    plant=plants()
    mouse,_=mice()
    rows=[]
    # 28 mouse groups, each uses two training state risks and one validation
    # risk. Bonferroni covers all of these conditional on the design, under
    # independent individuals and a binomial model for each population risk.
    ngroups=mouse[mouse.arm=="V"].env.nunique()
    tail=.05/(2*3*ngroups)
    for label,g in mouse.groupby("env"):
        if (g.arm=="V").any():
            rows.append(run("mouse",label,"first_exam",g[g.arm=="T"],g[g.arm=="V"],2,tail))
    for start,g in plant.groupby("year"):
        for label in ["flower","recruit"]:
            val=g[(g.arm=="V") & (g.groups==label)]
            if not val.empty:
                rows.append(run("plant",label,start,g[g.arm=="T"],val,3))
    df=pd.DataFrame(rows)
    is_mouse = df.kind=="mouse"
    ps=df.loc[is_mouse,["p_above","p_below"]].to_numpy()
    df.loc[is_mouse,["p_above_holm","p_below_holm"]]=holm(ps.flatten()).reshape(ps.shape)
    original=pd.read_csv(OUT/"absolute-risks.csv").query("year==2")
    df=df.merge(original[["kind","group","start","obs_low","obs_high","error_min"]],
                on=["kind","group","start"],validate="one_to_one")
    assert len(df)==len(original)==39
    assert np.allclose(df[["n_obs_min","n_obs_max"]],df[["obs_low","obs_high"]],equal_nan=True)
    observed=df.obs_low.notna()
    assert (df.loc[observed,"any_mix_gap"]<=df.loc[observed,"measured_gap"]+1e-12).all()
    assert (df.loc[observed,"any_mix_gap"]<=df.loc[observed,"error_min"]+1e-12).all()
    df.to_csv(OUT/"scope-audit.csv",index=False)
    for key,g in df.groupby("kind"):
        for col in ["error_min","measured_gap","any_mix_gap","confidence_gap"]:
            x=g[col];print(key,col,"defined",x.notna().sum(),"gap>5pp",(x>.05+1e-10).sum(),
                           "gap>0",(x>1e-10).sum())
    print(df[df.confidence_gap>1e-10][["group","confidence_gap","any_mix_conf_hi","obs_conf_lo"]].to_string(index=False))
    print(df[(df.p_above_holm<.05)|(df.p_below_holm<.05)][["group","p_above","p_above_holm","p_below_holm"]].to_string(index=False))

if __name__=="__main__":
    main()
