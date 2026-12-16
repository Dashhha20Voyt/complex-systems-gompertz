"""Out-of-scanner predictions of adult survival after loss of vigorous movement."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.stats import invgauss

OUT = Path(__file__).resolve().parent
GRID = np.arange(0, 30.01, .25)
QUARTILES = [.25, .50, .75]


def sf(x, grid):
    return 1 - np.searchsorted(np.sort(x), grid, side="right") / len(x)


def kernel(train, entries, grid, model, scale=1.):
    if model == 'direct':
        return sf(train.D, grid)
    remaining = np.maximum(0, (train.D - train.B).to_numpy()) * scale
    lag = grid[:, None] - np.asarray(entries)[None, :]
    if model == 'exponential':
        return np.exp(-lag.clip(min=0) / remaining.mean()).mean(axis=1)
    if model in ('independent', 'scaled'):
        return sf(remaining, lag).mean(axis=1)
    cuts = np.quantile(train.B, QUARTILES)
    source_bins = np.searchsorted(cuts, train.B)
    target_bins = np.searchsorted(cuts, entries)
    total = np.zeros(len(grid))
    for k in range(4):
        used = target_bins == k
        if used.any():
            total += sf(remaining[source_bins == k], lag[:, used]).sum(axis=1)
    return total / len(entries)


def landmark(train, entries, day, horizon, model):
    # Only identities/times of entries observed by 'day', plus cohort size, are needed.
    seen = entries[entries <= day]
    unseen_n = len(entries) - len(seen)
    if model == 'direct':
        return sf(train.D, np.array([horizon]))[0]
    score = 0.
    if len(seen):
        score += len(seen) * kernel(train, seen, np.array([horizon]), model)[0]
    if unseen_n:
        future = train.B[train.B > day].to_numpy()
        if not len(future):
            return np.nan
        score += unseen_n * kernel(train, future, np.array([horizon]), model)[0]
    return score / len(entries)


def scores(pred, true):
    return dict(mae=np.trapezoid(abs(pred - true), GRID)/30,
                ibs=np.trapezoid(true*(1-pred)**2 + (1-true)*pred**2, GRID)/30,
                **{f's{day}': pred[GRID == day][0] for day in (10,15,20)})


def predictions(groups, within_only=False):
    scores_all, curves = [], []
    for dst, cohort in groups.items():
        for dev, test in cohort.groupby('Device'):
            b = test.B.to_numpy()
            truth = sf(test.D, GRID)
            for src, pool in groups.items():
                if within_only and src != dst:
                    continue
                train = pool[pool.Device != dev]
                models = ['direct','independent','conditional']
                models += ['exponential'] if src == dst else ['scaled']
                for model in models:
                    scale = b.mean()/train.B.mean() if model == 'scaled' else 1.
                    pred = kernel(train, b, GRID, model, scale)
                    assert ((pred >= -1e-12) & (pred <= 1+1e-12)).all() and (np.diff(pred)<=1e-12).all()
                    common = dict(src=src, dst=dst, scanner=dev, n=len(test), model=model)
                    row = dict(**common, **scores(pred,truth), obs20=truth[GRID==20][0])
                    if src == dst:
                        row['forecast20_from15'] = landmark(train,b,15,20,model)
                        curves.extend(dict(**common,day=t,observed=o,predicted=p)
                                      for t,o,p in zip(GRID,truth,pred))
                    scores_all.append(row)
    return pd.DataFrame(scores_all), pd.DataFrame(curves)


def occupancy(g, start, end):
    valid = g[g.B < g.D]
    times = np.unique(np.r_[start,end,g.B,g.D])
    times = times[(times >= start) & (times <= end)]
    mids = (times[1:] + times[:-1]) / 2
    alive = len(g) - np.searchsorted(np.sort(g.D), mids, side='right')
    if (alive == 0).any():
        return np.nan
    post = (np.searchsorted(np.sort(valid.B), mids, side='right')
            - np.searchsorted(np.sort(valid.D), mids, side='right'))
    return np.dot(np.diff(times), post/alive)


def diagnostics(g):
    r = g.D-g.B
    b = g.B
    x = b - b.groupby(g['Plate.Name']).transform('mean')
    y = r - r.groupby(g['Plate.Name']).transform('mean')
    ranks = b.groupby(g['Plate.Name']).rank(pct=True)
    cov = np.cov(b,r,ddof=1)[0,1]
    assert np.isclose(g.D.var(), b.var()+r.var()+2*cov)
    s = sf(g.D, np.array([10,15,20]))
    i1,i2 = occupancy(g,10,15),occupancy(g,15,20)
    with np.errstate(divide='ignore',invalid='ignore'):
        h1,h2 = -np.diff(np.log(s))
    row = dict(n=len(g),ties=(r==0).sum(),reverse=(r<0).sum(),mean_B=b.mean(),mean_R=r.mean(),
               covariance=cov,corr=b.corr(r),within_plate_corr=x.corr(y),
               plate_slope=x.dot(y)/x.dot(x),
               early_R=r[ranks<=.25].mean(),late_R=r[ranks>.75].mean(),
               varD=g.D.var(),indep_var=b.var()+r.var(),
               ratio_observed=h2/h1,ratio_occupancy=i2/i1,
               effective_r1=h1/i1,effective_r2=h2/i2)
    return row


def randomization(f, rng, repetitions=4999):
    # Test the association of the two within-plate ranks, permitting arbitrary
    # differences in both marginal distributions between plates.
    residual = f.D-f.B
    def rank_bin(x):
        rank = x.groupby(f['Plate.Name']).rank(pct=True)
        return np.searchsorted(QUARTILES, rank)
    bbin, rbin = rank_bin(f.B), rank_bin(residual)
    blocks = list(f.groupby('Plate.Name').indices.values())
    expected = sum(np.outer(np.bincount(bbin[idx],minlength=4),
                            np.bincount(rbin[idx],minlength=4))/len(idx) for idx in blocks)
    def discrepancy(rcodes):
        tab = np.bincount(4*bbin+rcodes,minlength=16).reshape(4,4)
        return ((tab-expected)**2 / expected).sum()
    observed = discrepancy(rbin)
    shuffled = rbin.copy()
    nge = 0
    for _ in range(repetitions):
        for idx in blocks:
            shuffled[idx] = rng.permutation(rbin[idx])
        nge += discrepancy(shuffled) >= observed-1e-12
    return dict(stat=observed,p_mc=(1+nge)/(1+repetitions),repetitions=repetitions)


def window_predictions(within):
    records=[]
    for (name,mode),sub in within.groupby(['dst','model']):
        s = np.average(sub[['s10','s15','s20']],axis=0,weights=sub.n)
        h=-np.diff(np.log(s))
        records.append(dict(group=name,model=mode,ratio=h[1]/h[0],s10=s[0],s15=s[1],s20=s[2]))
    return records


def counterexample():
    # B=0 or 15; independent Weibull residual with increasing hazard 2u/100.
    def surv(t):
        return .1*np.exp(-(t/10)**2) + .9*np.exp(-(max(t-15,0)/10)**2)
    def p(t):
        return (.1*np.exp(-(t/10)**2) + (.9*np.exp(-((t-15)/10)**2) if t>=15 else 0))/surv(t)
    ints = [quad(p,lo,hi)[0] for lo,hi in [(10,15),(15,20)]]
    h = -np.diff(np.log([surv(t) for t in (10,15,20)]))
    return h[1]/h[0], ints[1]/ints[0]


def main():
    source = OUT / 'paired-worms.csv.gz'
    if not source.exists():
        source = OUT.parent/'three-wave-reserve'/'paired-worms.csv.gz'
    g = pd.read_csv(source).rename(columns={'slow_age':'B','expansion':'D'})
    assert len(g)==5604 and g.e_wrm.is_unique
    groups = dict(tuple(g.groupby('group')))
    diag, scans, hazards, robust, permutations = [], [], [], [], []
    rng = np.random.default_rng(20261215)
    for name, f in groups.items():
        diag.append(dict(group=name,**diagnostics(f)))
        permutations.append(dict(group=name,**randomization(f,rng)))
        robust.append(dict(group=name,**diagnostics(f[f.B<f.D])))
        for dev,sub in f.groupby('Device'):
            scans.append(dict(group=name,scanner=dev,**diagnostics(sub)))
        r = (f.D-f.B).clip(lower=0).to_numpy()
        for lo,hi in [(0,2),(2,4),(4,6),(6,8)]:
            at_risk = (r>=0) if lo==0 else (r>lo)
            deaths = (at_risk & (r<=hi)).sum()
            exposure = (r-lo).clip(0,hi-lo).sum()
            hazards.append(dict(group=name,lo=lo,hi=hi,n_start=at_risk.sum(),
                                deaths=deaths,exposure=exposure,hazard=deaths/exposure))
    sc,cu = predictions(groups)
    for label,table in [('diagnostics',diag),('scanner-diagnostics',scans),('residual-hazards',hazards),
                        ('predictions',sc),('within-curves',cu)]:
        pd.DataFrame(table).to_csv(OUT/(label+'.csv'),index=False)
    within=sc[sc.src==sc.dst].copy()
    within['err_20_from15']=(within.forecast20_from15-within.obs20).abs()
    assert within.forecast20_from15.notna().all()
    win = cu[cu.day.isin([10,15,20])].pivot(index=['dst','scanner','model'],
                     columns='day',values=['observed','predicted'])
    def excess(s):
        return (s[15]/s[10])**(19/7) - s[20]/s[15]
    shape = pd.DataFrame({'observed':excess(win.observed),'predicted':excess(win.predicted)})
    assert np.isfinite(shape.to_numpy()).all()
    shape['match']=(shape.observed>0)==(shape.predicted>0)
    shape.to_csv(OUT/'window-by-scanner.csv')
    within.groupby(['dst','model'])[['mae','ibs','err_20_from15']].mean().to_csv(OUT/'within-summary.csv')
    sc[sc.src!=sc.dst].groupby(['src','dst','model'])[['mae','ibs']].mean().to_csv(OUT/'transfer-summary.csv')
    corrected,_ = predictions({k:f[f.B<f.D] for k,f in groups.items()},within_only=True)
    for label,table in [('ordered-pairs-diagnostics',robust),('permutation',permutations),
                        ('window-predictions',window_predictions(within)),
                        ('ordered-pairs-folds',corrected)]:
        pd.DataFrame(table).to_csv(OUT/(label+'.csv'),index=False)
    # Independent checks on empirical convolution, occupancy and landmark observability.
    toy=pd.DataFrame({'B':[1.,2.,3.,5.], 'D':[2.,6.,6.,8.]})
    values=np.array([1.,4.])
    t=np.array([1.,3.,5.,8.])
    brute=sf((values[:,None]+(toy.D-toy.B).to_numpy()).ravel(),t)
    assert np.allclose(kernel(toy,values,t,'independent'),brute)
    assert np.isclose(occupancy(toy,0,3),1/4+1/3)
    for mode in ('exponential','independent','conditional'):
        assert np.isclose(landmark(toy,np.array([1.,4.]),2,5,mode),
                          landmark(toy,np.array([1.,99.]),2,5,mode))
    ig=[]
    for mean in (12,30):
        d=invgauss(1/8,scale=8*mean)
        for key,ts in [('fixed',np.array([10,15,20])),('scaled',mean*np.array([.5,.75,1]))]:
            h=-np.diff(d.logsf(ts))
            ig.append((mean,key,h[1]/h[0]))
    print('IG',ig,'Weibull observed vs occupancy',counterexample())
    print('Counts', len(sc),len(cu))


if __name__ == '__main__':
    main()
