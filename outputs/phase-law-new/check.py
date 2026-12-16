"""Reproduce the phase-law forecasts. Python with numpy and pandas.

phenology.csv is the first 9 columns of Miryeganeh's workbook, first sheet,
header in row 3. snail_Sheet1.csv is the unmodified first sheet of Auld's file.
No data in a held-out block estimate model parameters. Times in days.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from law import survival_from_rates

ROOT = Path(__file__).parent
MODELS = ['constant', 'renewal', 'donor']


def sources():
    bee = pd.read_csv(ROOT / 'Bee_Life_History_Traits_RSOS.csv', sep=';', decimal=',')
    assert not bee.duplicated(['experiment', 'beeID']).any()
    bee = bee.loc[bee.LSP.notna()].copy()
    bee['block'] = bee.experiment + ':' + bee.treatment
    bee['env'] = bee.experiment + ':' + bee.month
    bee = bee.rename(columns={'AFF': 'switch', 'LSP': 'end'})
    plant = pd.read_csv(ROOT / 'phenology.csv')
    assert not plant.duplicated(['Strains', 'Group', 'Cohorts', 'Replicates']).any()
    origin = pd.to_datetime(plant['Seeding date'])
    plant['switch'] = (pd.to_datetime(plant['Flowering initiation date'])-origin).dt.days
    plant['end'] = (pd.to_datetime(plant['Whole plant senescence date'])-origin).dt.days
    plant['block'] = plant.Cohorts
    plant['env'] = plant.Strains + ':' + plant.Group
    snail = pd.read_csv(ROOT / 'snail_Sheet1.csv')
    snail['block'] = snail.fam.astype(str)
    snail['env'] = snail.food + ':' + snail.mate
    snail = snail.rename(columns={'AFR': 'switch', 'AD': 'end'})
    cross = bee.assign(block=bee.experiment, env=bee.month)
    return [('bee', bee, 42), ('plant', plant, 210), ('snail', snail, 365),
            ('bee_cross_project', cross, 42)]


def survival(times, days):
    return 1-np.searchsorted(np.sort(times), days, side='right')/len(times)


def forecasts(train, days):
    transitioned = train.switch.notna()
    u = train.switch.fillna(train.end).to_numpy()
    start = train.loc[transitioned, 'switch'].to_numpy()
    v = (train.loc[transitioned, 'end']-start).to_numpy()
    alpha = len(start)/sum(u)
    beta = sum(~transitioned)/sum(u)
    if not len(v) or sum(v) <= 0:
        raise ValueError('Insufficient exposure after the transition')
    gamma = len(v)/sum(v)
    # Exact empirical convolution, pairing each observed transition with every
    # observed subsequent duration in its training stratum, with equal weights.
    starts = start[:, None]
    later = np.where(starts <= days, survival(v, days-starts), 0).sum(axis=0)/len(u)
    pred = {'constant': survival_from_rates(days,alpha,beta,gamma), 'renewal': survival(u, days)+later,
            'donor': survival(train.end, days)}
    for curve in pred.values():
        assert np.all(np.diff(curve) <= 1e-10) and np.all((curve >= -1e-10) & (curve <= 1+1e-10))
    return pred, dict(alpha=alpha, beta=beta, gamma=gamma, donor_n=len(u), donor_transitions=len(v))


def run():
    folds, curves, coefs = [], [], []
    for study, data, horizon in sources():
        assert data.end.gt(0).all() and (data.switch.dropna() >= 0).all()
        assert (data.switch.dropna() <= data.loc[data.switch.notna(), 'end']).all()
        days = np.arange(1, horizon+1)
        for block, test in data.groupby('block'):
            train = data.loc[data.block != block]
            row = dict(study=study, block=block, n=len(test))
            pooled = {m:np.zeros(horizon) for m in ['observed']+MODELS}
            sums = {m:0. for m in MODELS}
            for env, group in test.groupby('env'):
                other = train.loc[train.env == env]
                if other.empty:
                    raise ValueError(('No donor in environment', study, block, env))
                pred, coef = forecasts(other, days)
                obs = survival(group.end, days)
                coefs.append(dict(study=study, block=block, env=env, target_n=len(group), **coef))
                pooled['observed'] += len(group)*obs
                for m, prob in pred.items():
                    # Individual Brier error, averaged over both outcomes.
                    sums[m] += len(group)*np.mean(obs*(1-prob)**2+(1-obs)*prob**2)
                    pooled[m] += len(group)*prob
            for m in pooled:
                pooled[m] /= len(test)
            for m in MODELS:
                row[m+'_ibs'] = sums[m]/len(test)
                row[m+'_mae'] = np.mean(abs(pooled[m]-pooled['observed']))
            curves.append(pd.DataFrame(dict(study=study, block=block, day=days, **pooled)))
            folds.append(row)
    f = pd.DataFrame(folds)
    f.to_csv(ROOT/'folds.csv',index=False)
    pd.concat(curves,ignore_index=True).to_csv(ROOT/'curves.csv',index=False)
    pd.DataFrame(coefs).to_csv(ROOT/'coefficients.csv',index=False)
    summary = []
    for study,g in f.groupby('study',sort=False):
        row = dict(study=study, n=g.n.sum(), blocks=len(g))
        for m in MODELS:
            row[m+'_ibs'] = np.average(g[m+'_ibs'],weights=g.n)
            row[m+'_mae'] = np.average(g[m+'_mae'],weights=g.n)
        row['constant_wins'] = (g.constant_ibs<g.donor_ibs).sum()
        row['renewal_wins'] = (g.renewal_ibs<g.donor_ibs).sum()
        summary.append(row)
    out = pd.DataFrame(summary)
    out.to_csv(ROOT/'summary.csv',index=False)
    print(out.round(5).to_string(index=False))


if __name__ == '__main__':
    run()
