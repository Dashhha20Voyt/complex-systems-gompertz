"""Reanalyse previously used public cohorts. Run from any working directory."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import isotonic_regression
from scipy.stats import norm

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
FEATURES = ROOT / 'work/three-criteria'
ANIMAL = {'Caenorhabditis elegans', 'Mus musculus'}
HERB = 'Plantago lanceolata'


def direction_test():
    df = pd.read_csv(FEATURES / 'features.csv')
    y = pd.read_csv(FEATURES / 'outcomes.csv')
    assert set(df.loc[~df.a, 'row']) == set(y.row)
    df = df.merge(y, on='row', how='left', validate='1:1')
    assert not set(df.loc[df.a, 'unit']) & set(df.loc[~df.a, 'unit'])
    df['count'] = df.z.map(lambda z: int(z).bit_count() if pd.notna(z) else np.nan)
    trees = ~df.species.isin(ANIMAL | {HERB})
    df = df[~trees | df.dt.between(9.5, 10.5)].copy()
    results = []
    for sp, g in df.groupby('species'):
        m = int(g.m.iloc[0])
        tails = [f't{i}' for i in range(1, m + 1)]
        for i, t in enumerate(tails, 1):
            g[t] = (g['count'] >= i).where(g.a).astype(float)
        A, B = g[g.a], g[~g.a].copy()
        B['lower'] = B.y.fillna(0)
        B['upper'] = B.y.fillna(1)
        keys = ['env', 'band']
        cells = A.groupby(keys)[tails].mean()
        cells['na'] = A.groupby(keys).size()
        cells = cells.join(B.groupby(keys).agg(nb=('row','size'), nknown=('y','count'),
                            risk=('y','mean'), lower=('lower','mean'), upper=('upper','mean')), how='inner')
        for lo in range(1, int(g.band.max())):
            if not {lo, lo+1} <= set(cells.index.get_level_values(1)):
                continue
            c, d = (cells.xs(k, level='band') for k in (lo, lo+1))
            env = c.index.intersection(d.index)
            cap = pd.concat([c.loc[env,['na','nb']], d.loc[env,['na','nb']]],axis=1).min(axis=1)
            w = cap[cap >= 5].astype(float)
            if w.empty:
                continue
            w /= w.sum()
            c, d = c.loc[w.index], d.loc[w.index]
            tail = ((d[tails]-c[tails]).mul(w,axis=0)).sum().to_numpy()
            tol = 1e-12
            sign = ('equal' if np.max(abs(tail)) < tol else 'up' if min(tail) >= -tol
                    else 'down' if max(tail) <= tol else 'cross')
            # Cluster uncertainty for the entire profile; Bonferroni within this age pair.
            parts = []
            for band,cell,polarity in [(lo,c,-1),(lo+1,d,1)]:
                v = A[A.band.eq(band) & A.env.isin(w.index)].copy()
                for col in tails:
                    v[col] = polarity*v.env.map(w/cell.na)*(v[col]-v.env.map(cell[col]))
                parts.append(v[['unit',*tails]])
            marker_units = pd.concat(parts).groupby('unit')[tails].sum()
            n = len(marker_units)
            half = norm.ppf(1-0.05/(2*m))*np.sqrt((marker_units**2).sum().to_numpy()*n/(n-1))
            stable_order = ((sign=='up' and np.all(tail-half>0)) or
                            (sign=='down' and np.all(tail+half<0)))
            # Worst cases for unknown outcomes, never treating a missing record as a death.
            low = w @ (d.lower-c.upper)
            high = w @ (d.upper-c.lower)
            obs = w @ (d.risk-c.risk)
            # Fixed environmental weights. Cluster influence for the known-outcome contrast.
            influence = []
            for band,cell,polarity in [(lo,c,-1),(lo+1,d,1)]:
                v = B[B.band.eq(band) & B.env.isin(w.index) & B.y.notna()].copy()
                v['influence'] = polarity*v.env.map(w/cell.nknown)*(v.y-v.env.map(cell.risk))
                influence.append(v[['unit','influence']])
            totals = pd.concat(influence).groupby('unit').influence.sum()
            se = np.sqrt((totals**2).sum()*len(totals)/(len(totals)-1)) if len(totals)>1 and np.isfinite(obs) else np.nan
            results.append(dict(species=sp, younger=lo, older=lo+1, environments=len(w),
                         marker_n=int(c.na.sum()+d.na.sum()), outcome_n=int(c.nb.sum()+d.nb.sum()),
                         outcome_known=int(c.nknown.sum()+d.nknown.sum()), risk_clusters=len(totals),
                         tail_deltas='|'.join(f'{v:.8f}' for v in tail), prediction=sign,
                         marker_clusters=n, strict_order_supported=stable_order,
                         tail_ci_halfwidths='|'.join(f'{v:.8f}' for v in half),
                         delta_risk=obs, missing_lower=low, missing_upper=high,
                         known_ci_low=obs-1.96*se, known_ci_high=obs+1.96*se))
    out = pd.DataFrame(results)
    out.to_csv(OUT/'directions.csv',index=False)
    return out


def forest_curves():
    df = pd.read_csv(ROOT/'outputs/multi-age/panel.csv.gz')
    yrs = np.floor(df[['year','year1','year2']]).astype(int)
    df = df[(yrs.year1-yrs.year==10) & (yrs.year2-yrs.year1==10) & df.CR.between(0,100)].copy()
    df['x'] = 100-df.CR
    df['county_year'] = df.site.str.rsplit('-',n=1).str[0]+'/'+yrs.year.astype(str)
    df['plot_year'] = df.site+'/'+yrs.year.astype(str)
    inconsistent = df['first'].eq('dead') & df['last'].eq('alive')
    df['y10'] = df['first'].map({'dead':1.,'break':0.,'intact':0.})
    df.loc[df['last'].eq('alive'),'y10'] = 0.
    df['y20'] = df['last'].map({'dead':1.,'alive':0.})
    df.loc[df['first'].eq('dead'),'y20'] = 1.
    df.loc[inconsistent,['y10','y20']] = np.nan
    assert not df.tree.duplicated().any()
    print('Forest eligible:',len(df),'contradictory status:',inconsistent.sum())
    rows = []
    for field,min_donors in [('county_year',15),('plot_year',3)]:
        for target in sorted(df.SPCD.unique()):
            for env, subset in df.groupby(field):
                src = subset[subset.SPCD.ne(target)].dropna(subset=['y10','y20'])
                dst = subset[subset.SPCD.eq(target)]
                if len(src)<min_donors or not len(dst):
                    continue
                dst = dst[dst.x.between(src.x.min(),src.x.max())]
                if dst.empty:
                    continue
                stats = src.groupby('x').agg(den=('tree','size'),p10=('y10','mean'),p20=('y20','mean'))
                pred_at = {}
                for t in (10,20):
                    fitted = isotonic_regression(stats[f'p{t}'], weights=stats.den).x
                    pred_at[t] = np.interp(dst.x,stats.index,fitted)
                assert (pred_at[10] <= pred_at[20]+1e-10).all()
                for t in (10,20):
                    rows.append(pd.DataFrame(dict(scheme=field,species=int(target),env=env,plot=dst.site,
                                    tree=dst.tree,years=t,p=pred_at[t],baseline=src[f'y{t}'].mean(),
                                    observed=dst[f'y{t}'],donors=len(src))))
    v = pd.concat(rows, ignore_index=True)
    v.to_csv(OUT/'forest_predictions.csv.gz',index=False)
    summary = []
    for (scheme,sp,t),h in v.groupby(['scheme','species','years']):
        eligible = int(df.SPCD.eq(sp).sum())
        known = h.dropna(subset=['observed'])
        summary.append(dict(scheme=scheme,species=sp,years=t,baseline_eligible=eligible,
                            evaluated=len(h),plots=h['plot'].nunique(),known=len(known),
                            predicted_survival=1-h.p.mean(),env_survival=1-h.baseline.mean(),
                            observed_survival=1-h.observed.mean(),survival_lower=1-h.observed.fillna(1).mean(),
                            survival_upper=1-h.observed.fillna(0).mean(),
                            brier=((known.p-known.observed)**2).mean(),
                            brier_env=((known.baseline-known.observed)**2).mean()))
    out = pd.DataFrame(summary)
    out.to_csv(OUT/'forest_curves.csv',index=False)
    return out


if __name__ == '__main__':
    r = direction_test()
    directional = r[r.prediction.isin(['up','down']) & r.delta_risk.notna()].copy()
    directional['match'] = np.sign(directional.delta_risk) == directional.prediction.map({'up':1,'down':-1})
    print(r.prediction.value_counts(),r.species.nunique(),directional.match.value_counts())
    print(r[r.species.isin(ANIMAL|{HERB})].to_string(index=False))
    print(forest_curves().round(4).to_string(index=False))
