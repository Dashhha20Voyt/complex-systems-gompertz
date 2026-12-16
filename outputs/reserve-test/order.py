"""Sharp, calibration-free contrasts for a common monotone response."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from predict import edges, eligible
from fetch import HERE, TEST

def contrast(g, reserve, label, name, window, rng):
    side,low,high = edges(g)
    risk_rank = (rankdata(-reserve)-0.5)/len(g)
    # Construct every possible threshold contrast before reading any outcomes.
    keep = side != 0
    age = side[keep]
    x = np.asarray(reserve)[keep]
    levels, ix = np.unique(x,return_inverse=True)
    old = age==1
    young = age==-1
    no,ny = old.sum(),young.sum()
    signed = old/no-young/ny
    diff = np.r_[0,np.cumsum(np.bincount(ix,weights=signed))]
    diff[abs(diff)<1e-12] = 0
    lower,upper = 100*diff.min(),100*diff.max()
    rank_shift = 100*signed@risk_rank[keep]
    direction = 'both' if lower<0<upper else 'up_or_equal' if upper>0 else 'down_or_equal' if lower<0 else 'equal'
    y = g.y.to_numpy()[keep]
    observed = 100*(signed@y)
    group, ids = np.unique(g.cluster.to_numpy()[keep],return_inverse=True)
    # Cluster multiplier bands for the entire curve E_old[Y-I(C<=c)] - E_young[...].
    # Fixed age cut points. Use cumulative sums over tied reserve values.
    order = np.argsort(ix)
    ends = np.cumsum(np.bincount(ix))-1
    errors, changes = [],[]
    for _ in range(20):
        w = rng.standard_normal((50,len(group)))[:,ids]
        w[:,old] -= w[:,old].mean(axis=1,keepdims=True)
        w[:,young] -= w[:,young].mean(axis=1,keepdims=True)
        w *= signed
        dy = w@y
        df = np.cumsum(w[:,order],axis=1)[:,ends]
        errors.extend(np.max(abs(dy[:,None]-df),axis=1))
        changes.extend(dy)
    radius = 100*np.quantile(errors,.95)
    gap = max(observed-upper,lower-observed,0.)
    return dict(window=window,species=name,proxy=label,n=len(g),clusters=len(group),
        young_max=low,old_min=high,n_young=ny,n_old=no,young_pct=100*y[young].mean(),
        old_pct=100*y[old].mean(),observed=observed,observed_se=100*np.std(changes),
        lower=lower,upper=upper,direction=direction,rank_shift=rank_shift,
        rank_correct=int(np.sign(rank_shift)==np.sign(observed)),
        outside=gap>1e-9,gap=gap,radius=radius,excess_lower=max(0.,gap-radius))

def mammals(folder,rng):
    a = pd.read_csv(folder/'analysis16_mammals.csv',low_memory=False,dtype={'id':str})
    mouse = a[a.domain=='mouse'].sort_values(['id','age'])
    for window,frame in [('first',mouse.drop_duplicates('id')),('visits',mouse)]:
        yield contrast(frame,-frame.x,'minus_FI','Mus musculus',window,rng)
    for sex,g in a[a.domain=='human'].groupby('sex'):
        yield contrast(g,-g.x,'grip','Homo sapiens',str(sex),rng)

def main(folder):
    rng = np.random.default_rng(815163)
    rows = list(mammals(folder,rng))
    pd.DataFrame(rows).to_csv(HERE/'mammals.csv',index=False)
    t = pd.read_csv(folder/'reserve16.csv')
    t = t[t.state.isin(TEST)]
    for window,a,b in [('main',8,12),('narrow',9.5,10.5)]:
        for name,g in t[t.dt.between(a,b)].groupby('species'):
            if eligible(g):
                for label,reserve in [('crown',g.CR),('size_crown',g.DIA*g.CR/100)]:
                    rows.append(contrast(g,reserve,label,name,window,rng))
    pd.DataFrame(rows).to_csv(HERE/'bounds.csv',index=False)

if __name__ == '__main__':
    main(Path(sys.argv[1]))

