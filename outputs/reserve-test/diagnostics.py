"""Supplementary checks. These were chosen after the mammalian direction results."""
from pathlib import Path
import math, sys
import numpy as np
import pandas as pd
from scipy.optimize import isotonic_regression
from predict import edges
from fetch import HERE, TEST

def isotonic(train, test, column):
    # Equal measured scores receive a common fitted probability.
    tab = train.groupby(column).y.agg(['mean','size'])
    fitted = isotonic_regression(tab['mean'].to_numpy(),weights=tab['size'].to_numpy()).x
    return np.interp(test[column],tab.index.to_numpy(),fitted)

def cohort_check(folder):
    t = pd.read_csv(folder/'analysis16_mammals.csv',low_memory=False,dtype={'id':str})
    mouse = t[t.domain=='mouse'].sort_values(['id','age']).drop_duplicates('id')
    frames = [('mouse',mouse)]
    frames.extend(('human_'+str(sex),g) for sex,g in t[t.domain=='human'].groupby('sex'))
    rows, folds = [],[]
    for name,g in frames:
        g = g.copy()
        g['side'] = edges(g)[0]
        g['fold'] = g.cluster if name=='mouse' else g.group
        for key,test in g.groupby('fold'):
            train = g[g.fold!=key]
            assert not set(train.id)&set(test.id)
            g.loc[test.index,'reserve'] = isotonic(train,test,'x')
            g.loc[test.index,'age_only'] = isotonic(train,test,'age')
            g.loc[test.index,'constant'] = train.y.mean()
            folds.append(dict(sample=name,fold=key,n=len(test),events=int(test.y.sum())))
        for model in ['y','reserve','age_only','constant']:
            young = g.loc[g.side==-1,model].mean()
            old = g.loc[g.side==1,model].mean()
            rows.append(dict(sample=name,model=model,young=100*young,old=100*old,
                delta=100*(old-young),brier=np.mean((g[model]-g.y)**2) if model!='y' else np.nan))
    pd.DataFrame(rows).to_csv(HERE/'cohorts.csv',index=False)
    pd.DataFrame(folds).to_csv(HERE/'folds.csv',index=False)

def contributions(folder, shared=False):
    # Equal weighting over all orders of replacing the species mean by actual measurements.
    t = pd.read_csv(folder/'reserve16.csv')
    t = t[t.state.isin(TEST)]
    coef = pd.read_csv(HERE/'coefficients.csv')
    forecasts = pd.read_csv(HERE/'forecasts.csv')
    prefix = 'shared_' if shared else ''
    if shared:
        forecasts = pd.read_csv(HERE/'replication.csv').query("window=='shared'").copy()
        forecasts['window'] = 'main'
        fit = pd.read_csv(HERE/'replication_coefficients.csv').query("window=='shared' and model=='environment'").iloc[0].to_dict()
        coef = pd.DataFrame([dict(fit,window='main',species=name) for name in forecasts.species])
    rows,curves = [],[]
    for row in coef.query("window=='main' and model=='environment'").itertuples():
        g = t[t.species==row.species].copy()
        side = edges(g)[0]
        features = dict(diameter=row.log_diameter*np.log(g.DIA.to_numpy()),
            crown=row.crown*g.CR.to_numpy()/100,
            standing=row.standing*g.standing.to_numpy(),duration=np.log(g.dt.to_numpy()))
        values = {}
        for subset in range(16):
            log_h = row.intercept + sum(v if subset & (1<<j) else v.mean()
                                        for j,v in enumerate(features.values()))
            prob = np.broadcast_to(-np.expm1(-np.exp(log_h)),(len(g),))
            values[subset] = 100*(prob[side==1].mean()-prob[side==-1].mean())
        parts = {}
        for j,key in enumerate(features):
            bit = 1<<j
            parts[key] = sum((values[s|bit]-values[s])/(4*math.comb(3,s.bit_count()))
                             for s in range(16) if not s&bit)
        assert abs(sum(parts.values())-values[15])<1e-8
        target = forecasts[(forecasts.window=='main') & (forecasts.species==row.species)].iloc[0]
        assert abs(target.environment_delta-values[15])<1e-8
        rows.append(dict(species=row.species,**parts,predicted=values[15],observed=target.delta))
        g['prediction'] = prob
        for band,v in g.groupby(pd.qcut(g.age,5,duplicates='drop'),observed=True):
            curves.append(dict(species=row.species,age_min=v.age.min(),age_max=v.age.max(),
                mean_age=v.age.mean(),n=len(v),events=int(v.y.sum()),years=v.dt.mean(),
                predicted_pct=100*v.prediction.mean(),observed_pct=100*v.y.mean()))
    pd.DataFrame(rows).to_csv(HERE/(prefix+'contributions.csv'),index=False)
    pd.DataFrame(curves).to_csv(HERE/(prefix+'profiles.csv'),index=False)

if __name__ == '__main__':
    folder = Path(sys.argv[1])
    cohort_check(folder)
    contributions(folder)
    contributions(folder,shared=True)

