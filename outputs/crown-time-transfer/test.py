"""Transfer a clock estimated from live deterioration to recovery and death."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
data = pd.read_csv(out / 'panel.csv.gz')
species = [122, 202]
keys = ['cluster','MEASYEAR','MEASYEAR2','band','start']
data['n'] = 1
for label, mask in [('good', data.finish.eq(0)), ('poor', data.finish.eq(1)),
                    ('dead', data.finish.eq(2)), ('alive_unscored', data.alive_unscored)]:
    data[label] = mask.astype(int)
fields = ['n','good','poor','dead','alive_unscored']
cells = data.groupby(keys + ['SPCD'])[fields].sum().unstack('SPCD').dropna().copy()
common = cells['n'].min(axis=1)
raw = cells.groupby('start').sum()
raw.to_csv(out / 'counts_both_splits.csv')
for sp in species:
    weights = common / cells['n',sp]
    for field in fields:
        cells[field,sp] *= weights
sites = sorted(cells.index.get_level_values('cluster').unique())
train = np.array([int.from_bytes(sha256(('crown-time/v1/' + k).encode()).digest()[:4],'big') % 2 == 0 for k in sites])
audit = []
rawcells = data.groupby(keys + ['SPCD'])[fields].sum().unstack('SPCD').dropna()
for fold, ids in [('train',np.array(sites)[train]), ('test',np.array(sites)[~train])]:
    sub = rawcells[rawcells.index.get_level_values('cluster').isin(ids)]
    for state in [0,1]:
        sel = sub.xs(state, level='start')
        for sp in species:
            row = {f:int(sel[f,sp].sum()) for f in fields}
            audit.append(dict(fold=fold, start=state, species=sp, plots=sel.index.get_level_values('cluster').nunique(), **row))
pd.DataFrame(audit).to_csv(out/'audit.csv',index=False)
grouped = cells.groupby(['cluster','start']).sum().reindex(pd.MultiIndex.from_product([sites,[0,1]], names=['cluster','start']),fill_value=0)
counts = np.empty((len(sites),2,2,len(fields)))
for j, sp in enumerate(species):
    counts[:,j,:,:] = grouped.xs(sp,level='SPCD',axis=1)[fields].to_numpy().reshape(len(sites),2,len(fields))

def rates(x):
    n,good,poor,dead,unscored = x.T
    valid_live = good+poor
    return poor[0]/valid_live[0], good[1]/valid_live[1], dead/(valid_live+unscored+dead)

def donor_matrix(p):
    loss, recovery, mortality = rates(p)
    return (1-mortality[:,None])*np.array([[1-loss,loss],[recovery,1-recovery]])

def fit_clock(u,loss):
    # U^a = (hi^a*(U-lo*I) + lo^a*(hi*I-U))/(hi-lo).
    lo, hi = np.sort(np.linalg.eigvals(u).real)
    if not 0 < lo < hi <= 1+1e-12:
        return np.nan, np.nan, 'invalid_spectrum'
    eye = np.eye(2)
    large, small = (u-lo*eye)/(hi-lo), (hi*eye-u)/(hi-lo)
    generator = np.log(hi)*large + np.log(lo)*small
    if np.max(generator.sum(axis=1)) > 1e-10 or min(generator[0,1],generator[1,0]) < -1e-10:
        return np.nan, np.nan, 'nonembeddable'
    ceiling = large[0,1]/large[0].sum()
    if not 0 < loss < ceiling:
        return np.nan, ceiling, 'unreachable'
    q = (large[0,1]-loss*large[0].sum())/(loss*small[0].sum()-small[0,1])
    a = np.log(q)/np.log(lo/hi)
    predicted = large*hi**a+small*lo**a
    assert abs(predicted[0,1]/predicted[0].sum()-loss) < 1e-8
    return a, ceiling, predicted

def forecast_on_local_source(u, alpha):
    lo, hi = np.sort(np.linalg.eigvals(u).real)
    if not 0 < lo < hi <= 1+1e-12:
        return None
    identity = np.eye(2)
    large,small = (u-lo*identity)/(hi-lo),(hi*identity-u)/(hi-lo)
    log_u = np.log(hi)*large + np.log(lo)*small
    if np.max(log_u.sum(axis=1)) > 1e-10 or min(log_u[0,1],log_u[1,0]) < -1e-10:
        return None
    return hi**alpha*large + lo**alpha*small

def run(train_data, test_data):
    ref = donor_matrix(train_data[0])
    a, ceiling, projected = fit_clock(ref,rates(train_data[1])[0])
    test_loss,test_rec,test_dead = rates(test_data[1])
    mix = test_data[1,:,0] / test_data[1,:,0].sum()
    ref_loss, ref_rec, ref_dead = rates(train_data[0])
    val = {'loss_source':ref_loss,'loss_target_train':rates(train_data[1])[0],
           'alpha':a,'max_loss':ceiling,'loss_target_test':test_loss,
           'recovery_target':test_rec,'recovery_unscaled':ref_rec,
           'mortality_target':mix @ test_dead,'mortality_unscaled':mix @ ref_dead,
           'mortality0_target':test_dead[0],'mortality1_target':test_dead[1]}
    # Separate finite-interval hypothesis: this coefficient uses only observed
    # deterioration in both species. It is not a continuous-time generator.
    interval_ratio = np.log1p(-val['loss_target_train']) / np.log1p(-ref_loss)
    val['loss_only_interval_ratio'] = interval_ratio
    val['interval_recovery_pred'] = -np.expm1(interval_ratio*np.log1p(-ref_rec))
    val['interval_mortality_pred'] = mix @ (-np.expm1(interval_ratio*np.log1p(-ref_dead)))
    if isinstance(projected,str):
        return val,projected
    val['recovery_pred'] = projected[1,0]/projected[1].sum()
    val['mortality_pred'] = mix @ (1-projected.sum(axis=1))
    val['loss_error'] = val['loss_target_train']-test_loss
    # Sensitivity: observed pines on the validation plots supply the local baseline;
    # the clock is still the training clock, and no Douglas-fir outcomes are used.
    local_ref = donor_matrix(test_data[0])
    local = forecast_on_local_source(local_ref,a)
    if local is not None:
        val['local_recovery_pred'] = local[1,0]/local[1].sum()
        val['local_mortality_pred'] = mix @ (1-local.sum(axis=1))
        val['local_recovery_error'] = val['local_recovery_pred']-test_rec
        val['local_mortality_error'] = val['local_mortality_pred']-val['mortality_target']
    for k in ['recovery','mortality']:
        val[k+'_error'] = val[k+'_pred']-val[k+'_target']
        val[k+'_base_error'] = val[k+'_unscaled']-val[k+'_target']
    return val,'ok'

def complete(x):
    return x.sum(axis=0)

train_data, test_data = counts[train],counts[~train]
point,status = run(complete(train_data),complete(test_data))
from scipy.linalg import expm, logm
if status == 'ok':
    source = donor_matrix(complete(train_data)[0])
    projected = expm(point['alpha']*logm(source))
    assert np.isclose(projected[1,0]/projected[1].sum(),point['recovery_pred'])
    assert np.isclose(projected[0,1]/projected[0].sum(),point['loss_target_train'])
    assert set(np.array(sites)[train]).isdisjoint(np.array(sites)[~train])
rng = np.random.default_rng(20261215)
draws,statuses = [],[]
for _ in range(2000):
    tr = train_data[rng.integers(len(train_data),size=len(train_data))]
    te = test_data[rng.integers(len(test_data),size=len(test_data))]
    vals,flag = run(complete(tr),complete(te))
    draws.append(vals)
    statuses.append(flag)
summary = pd.DataFrame({'estimate':pd.Series(point)}).join(pd.DataFrame(draws).quantile([.025,.975]).T)
summary.to_csv(out/'results.csv')
print('plots train/test',len(train_data),len(test_data),'fit:',status,'bootstrap:',pd.Series(statuses).value_counts().to_dict())
print(summary.round(4).to_string())
print(pd.DataFrame(audit).to_string(index=False))
