"""Transfer a frozen Acropora forecast to the Galaxea deposit. Run predict then score."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from numpy.polynomial import Polynomial
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT/'work/second-coral/FeedExp_Data.csv'
SOURCE = OUT.parent/'coral-reserve-law/fits.csv'
DATES = pd.to_datetime(['2024-'+s for s in (
    '05-27 06-03 06-10 06-17 06-25 07-01 07-08 07-15 07-22 07-29 07-05 07-12 '
    '07-20 07-27 08-02 08-09 08-16 08-23 08-30 09-06 09-13 09-20 09-27 10-04').split()])
AGES = [(3,17),(2,3)]
P = float(pd.read_csv(SOURCE).query("study=='light' and climate=='Current' and omit=='none'").a.item())
TREATMENTS = ['Control','1 Feed','2 Feed']


def load():
    if not DATA.exists():
        import requests
        DATA.parent.mkdir(parents=True,exist_ok=True)
        r = requests.get('https://ndownloader.figshare.com/files/58115794',timeout=40)
        r.raise_for_status()
        DATA.write_bytes(r.content)
    assert hashlib.md5(DATA.read_bytes()).hexdigest()=='f9edab9910a697cefc4183084886d32b'
    d = pd.read_csv(DATA)
    assert len(d)==4320 and not d.duplicated(['Week','Plug']).any()
    assert d[['Polyps','Recruits','Tray','Plug']].notna().all().all()
    assert (d.Polyps>=d.Recruits).all() and (d.Polyps.eq(0)==d.Recruits.eq(0)).all()
    assert d.groupby('Plug').Treatment.nunique().max()==1 and d.groupby('Plug').Tray.nunique().max()==1
    assert not d.sort_values('Week').groupby('Plug').Recruits.diff().gt(0).any()
    return d


def windows():
    return [w for w in range(20) if (DATES[w+4]-DATES[w]).days==28 and
            DATES[w:w+5].is_monotonic_increasing]


def shapes(g):
    """Coefficients of the sharp lower and upper polynomials for arbitrary p in [0,1]."""
    lower, upper = np.zeros(40), np.zeros(40)
    for r, k in zip(g.Recruits,g.Polyps):
        if not r:
            continue
        mean, rem = divmod(k,r)
        lower[mean] += r-rem
        lower[mean+1] += rem
        upper[1] += r-1
        upper[k-r+1] += 1
    assert np.isclose(lower.sum(),upper.sum())
    return lower/lower.sum(),upper/upper.sum()


def extrema(coef):
    f = Polynomial(coef).trim()
    points = [0.,1.]
    for root in f.deriv().roots():
        if abs(root.imag)<1e-8 and 0<root.real<1:
            points.append(root.real)
    values = f(np.array(points))
    return values.min(),values.max()


def forecast(d):
    assert {2,3,17} <= set(windows())
    rows = []
    for tr in TREATMENTS:
        g = d[d.Treatment.eq(tr)]
        for young,old in AGES:
            a,b = (g[g.Week.eq(w)] for w in (young,old))
            for weights in ['colony','fixed_tray']:
                if weights=='colony':
                    la,ua = shapes(a)
                    lb,ub = shapes(b)
                else:
                    c = a.groupby('Tray').Recruits.sum()
                    e = b.groupby('Tray').Recruits.sum()
                    ww = c*e/(c+e)
                    ww /= ww.sum()
                    la,ua = np.sum([weight*np.array(shapes(a[a.Tray.eq(t)])) for t,weight in ww.items()],axis=0)
                    lb,ub = np.sum([weight*np.array(shapes(b[b.Tray.eq(t)])) for t,weight in ww.items()],axis=0)
                lower,upper = lb-ua,ub-la
                evalp = lambda z: float(Polynomial(z)(P))
                rows.append(dict(treatment=tr,young=young,old=old,weights=weights,p=P,
                            size_pred=P-P**2,young_lo=evalp(la),young_hi=evalp(ua),
                            old_lo=evalp(lb),old_hi=evalp(ub),pred_lo=evalp(lower),
                            pred_hi=evalp(upper),any_p_lo=extrema(lower)[0],any_p_hi=extrema(upper)[1]))
    f = pd.DataFrame(rows)
    f.to_csv(OUT/'forecast.csv',index=False)
    (OUT/'forecast.sha256').write_text(hashlib.sha256((OUT/'forecast.csv').read_bytes()).hexdigest())
    print('Frozen forecast',P,'size contrast',P-P**2)


def transitions(g,w):
    assert w in windows()
    base = g[g.Week.eq(w)].copy()
    end = g[g.Week.eq(w+4)].set_index('Plug').Recruits
    assert set(base.Plug)==set(end.index)
    base['lost'] = base.Recruits-base.Plug.map(end)
    assert (base.lost>=0).all()
    return base


def age_results(g,row,rng):
    a,b = (transitions(g,w).groupby('Tray')[['lost','Recruits']].sum().sort_index()
           for w in (row.young,row.old))
    assert a.index.equals(b.index)
    def rates(ix):
        da,na = (a[k].to_numpy()[ix] for k in ['lost','Recruits'])
        db,nb = (b[k].to_numpy()[ix] for k in ['lost','Recruits'])
        if row.weights=='colony':
            return da.sum(axis=-1)/na.sum(axis=-1),db.sum(axis=-1)/nb.sum(axis=-1)
        w = na*nb/(na+nb)
        return (w*da/na).sum(axis=-1)/w.sum(axis=-1),(w*db/nb).sum(axis=-1)/w.sum(axis=-1)
    q0,q1 = rates(np.arange(len(a)))
    v0,v1 = rates(rng.integers(len(a),size=(12000,len(a))))
    lo,hi = np.quantile(v1-v0,[.025,.975])
    return dict(**row._asdict(),young_deaths=a.lost.sum(),young_n=a.Recruits.sum(),
                old_deaths=b.lost.sum(),old_n=b.Recruits.sum(),q_young=q0,q_old=q1,
                observed=q1-q0,boot_lo=lo,boot_hi=hi)


def cp(k,n,alpha):
    return (beta.ppf(alpha/2,k,n-k+1) if k else 0.,
            beta.ppf(1-alpha/2,k+1,n-k) if k<n else 1.)


def sizes(g):
    cells, counts = [], []
    for w in windows():
        s = transitions(g,w)
        s = s[s.Recruits.eq(1)]
        a,b = (s[s.Polyps.eq(i)] for i in [1,2])
        if len(a) and len(b):
            counts.append((len(a),a.lost.sum(),len(b),b.lost.sum()))
            cells.append(pd.concat([a,b]))
    if not cells:
        return dict(weeks=0)
    all_cells = pd.concat(cells)
    n1,d1,n2,d2 = np.array(counts,dtype=int).T
    weights = n1*n2/(n1+n2)
    weights /= weights.sum()
    ranges = []
    for a,b,c,d in counts:
        alo,ahi = cp(b,a,.05/(2*len(cells)))
        blo,bhi = cp(d,c,.05/(2*len(cells)))
        ranges.append([alo-bhi,ahi-blo])
    lo,hi = weights @ np.array(ranges)
    return dict(weeks=len(cells),week_labels='|'.join(map(str,sorted(all_cells.Week.unique()))),
                n1=n1.sum(),n2=n2.sum(),d1=d1.sum(),d2=d2.sum(),
                plugs1=all_cells[all_cells.Polyps.eq(1)].Plug.nunique(),
                plugs2=all_cells[all_cells.Polyps.eq(2)].Plug.nunique(),trays=all_cells.Tray.nunique(),
                observed=weights@(d1/n1-d2/n2),conditional_ci_lo=lo,conditional_ci_hi=hi)


def mixed_bounds(g,mode,rng):
    v=transitions(g,17)
    total=v.Recruits.sum()
    extra=v.Polyps-v.Recruits
    v=v[v.Recruits.gt(0) & (extra.isin([0,1]) if mode=='all_identified' else extra.eq(1))].copy()
    v['n2']=v.Polyps-v.Recruits
    v['n1']=v.Recruits-v.n2
    v['d2lo']=np.maximum(0,v.lost-v.n1)
    v['d2hi']=np.minimum(v.lost,v.n2)
    tab=v.groupby('Tray')[['n1','n2','lost','d2lo','d2hi']].sum().reindex(sorted(g.Tray.unique()),fill_value=0)
    def interval(arr):
        x,y,d,lo,hi=arr.T
        with np.errstate(divide='ignore',invalid='ignore'):
            return (d-hi)/x-hi/y,(d-lo)/x-lo/y
    sums=tab.sum()
    a,b=interval(tab.to_numpy().sum(axis=0))
    draws=tab.to_numpy()[rng.integers(len(tab),size=(12000,len(tab)))].sum(axis=1)
    left,right=interval(draws)
    valid=np.isfinite(left)&np.isfinite(right)
    return dict(scope=mode,n1=sums.n1,n2=sums.n2,deaths=sums.lost,coverage=(sums.n1+sums.n2)/total,
                d2_min=sums.d2lo,d2_max=sums.d2hi,obs_min=a,obs_max=b,
                outer_lo=np.quantile(left[valid],.025) if valid.any() else np.nan,
                outer_hi=np.quantile(right[valid],.975) if valid.any() else np.nan,
                bootstrap_support=valid.mean(),fit_trays=tab.n2.gt(0).sum())


def score(d):
    path=OUT/'forecast.csv'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==(OUT/'forecast.sha256').read_text()
    frozen=pd.read_csv(path)
    rng=np.random.default_rng(20261215)
    ages=[age_results(d[d.Treatment.eq(row.treatment)],row,rng) for row in frozen.itertuples(index=False)]
    s=[]; bounds=[]
    for tr in TREATMENTS:
        g=d[d.Treatment.eq(tr)]
        s.append(dict(treatment=tr,predicted=P-P**2,**sizes(g)))
        bounds.extend(dict(treatment=tr,predicted=P-P**2,**mixed_bounds(g,m,rng))
                      for m in ['all_identified','shared_plugs'])
    for name,rows in [('age',ages),('singletons',s),('size_bounds',bounds)]:
        tab=pd.DataFrame(rows)
        tab.to_csv(OUT/(name+'.csv'),index=False)
        print(name,tab.round(4).to_string(index=False))
    dates=d.groupby('Week').Date.first().reset_index()
    dates['parsed']=DATES
    dates['window28']=dates.Week.isin(windows())
    dates.to_csv(OUT/'dates.csv',index=False)


if __name__=='__main__':
    frame=load()
    {'predict':forecast,'score':score}[sys.argv[1]](frame)
