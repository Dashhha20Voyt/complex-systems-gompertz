"""Out-of-site landmark predictions. Run with numpy, pandas and scipy.

Australia: AIMS 7e4d3f91-a85f-47e1-802c-09b506f21fe5, original CSVs.
Florida: Koval et al., doi:10.7717/peerj.9978/supp-4, workbook sheets
'exp 1 raw' and 'surv exp 1' exported without modification as the Florida CSVs.
The observational unit is a plug in Australia and an outplanted fragment in Florida.
No protection contrast is available in the Florida arm. Field baseline at the
landmark is shared by the two nested models. No tuning on the held-out site.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

ROOT = Path(__file__).parent


def australian_data():
    keys = ['Site', 'DeviceNumber', 'DeviceType', 'PlugNumber', 'PlugPosition', 'LifeStage']
    survival = pd.read_csv(ROOT / 'SurvivalNew1.csv')
    wide = survival.pivot(index=keys, columns='Timepoint', values='Survival').reset_index()
    grazing = pd.read_csv(ROOT / 'Grazing.csv')
    joint = grazing.merge(wide, on=keys, validate='one_to_one')
    print('Australian early records, linked, discordant:', len(grazing), len(joint),
          (joint[2] != joint.CoralSurvival).sum())
    frame = joint.loc[joint[2].eq(1) & joint.CoralSurvival.eq(1)].copy()
    fish = pd.read_csv(ROOT / 'Fish_Diver Surveys_Long.csv')
    early_fish = fish[fish.Timepoint.eq(0)].groupby('Site')['Labridae (Scarinae)'].mean()
    frame['fish_per_10'] = frame.Site.map(early_fish) / 10
    frame['protection'] = frame.DeviceType.eq('Exclusion').astype(int)
    frame['side'] = frame.PlugPosition.eq('Side').astype(int)
    frame['protection_side'] = frame.protection * frame.side
    frame['spat'] = frame.LifeStage.eq('spat').astype(int)
    frame['y'] = frame[240]
    assert set(frame.DeviceType) == {'Exclusion', 'Control'}
    assert frame[['fish_per_10', 'Grazing', 'y']].notna().all().all()
    return frame


def florida_data():
    frame = pd.read_csv(ROOT / 'florida_early_tissue.csv')
    fates = pd.read_csv(ROOT / 'florida_fates.csv')
    fates = fates.loc[fates['Status 1 Week'].eq('Alive')].copy()
    for data in (frame, fates):
        data['Species'] = data.Species.str.strip()
    assert set(frame.Method) == {'Puck'}
    assert set(frame['Status 6 month'].dropna()) == {'Healthy', 'Unhealthy'}
    frame['y'] = frame['Status 6 month'].notna().astype(int)
    counts = pd.crosstab(fates.Species, fates['Status 6 month'])
    assert frame.groupby('Species').size().eq(counts.sum(axis=1)).all()
    assert frame.groupby('Species').y.sum().eq(counts.Alive).all()
    frame['site'] = frame.Location
    frame['depth_m'] = frame.Location.str.extract(r'Reef (\d)')[0].map(
        {'1': 6.0, '2': 7.5, '3': 6.4})
    frame['log_size'] = np.log(pd.to_numeric(frame['Initial Size'], errors='coerce'))
    loss = frame['1 Week Predation %']
    assert loss.between(0, 1).all() and (loss.gt(0) == frame.Predation.eq('Bite')).all()
    frame['loss_per_10pp'] = loss / .1
    for species in ['OFAV', 'PCLI', 'PSTR']:
        frame[species] = frame.Species.eq(species).astype(int)
    return frame, counts.Missing


def predict(train, test, features):
    a = train[features].astype(float)
    medians = a.median()
    center = a.fillna(medians).mean()
    x = a.fillna(medians).to_numpy() - center.to_numpy()
    xt = test[features].astype(float).fillna(medians).to_numpy() - center.to_numpy()
    y = train.y.to_numpy()
    assert np.isfinite(x).all() and np.isfinite(xt).all()

    def objective(params):
        z = params[0] + x @ params[1:]
        dev = expit(z) - y
        # Fixed, weak ridge penalty, intercept exempt. No outcome-based tuning.
        loss = np.sum(np.logaddexp(0., z) - y * z) + .5 * np.sum(params[1:]**2) / 2.5**2
        grad = np.r_[dev.sum(), x.T @ dev + params[1:] / 2.5**2]
        return loss, grad

    fit = minimize(objective, np.zeros(1 + len(features)), jac=True, method='L-BFGS-B',
                   options={'ftol': 1e-13, 'gtol': 1e-8, 'maxiter': 1000})
    if not fit.success:
        raise RuntimeError(fit.message)
    return expit(fit.x[0] + xt @ fit.x[1:])


def validate(frame, study, group, baseline, marker):
    folds, predictions = [], []
    for site, test in frame.groupby(group):
        train = frame.loc[frame[group] != site]
        p0 = predict(train, test, baseline)
        p1 = predict(train, test, baseline + [marker])
        target = test.y.to_numpy()
        errors = [np.mean((target - p)**2) for p in (p0, p1)]
        folds.append(dict(study=study, site=site, n=len(test), positive=int(target.sum()),
                          marked=int(test[marker].gt(0).sum()),
                          baseline=errors[0], with_marker=errors[1], gain=errors[0]-errors[1]))
        predictions.append(test.assign(p0=p0, p1=p1, site=site))
    return pd.DataFrame(folds), pd.concat(predictions)


def alive_bounds(scores, missing_by_species):
    # Predictions stay fixed. For a blank fragment the maximum number of
    # unverified live corals per species is the recorded number 'Missing'.
    # Remaining blank rows include all verified deaths. Site-equal weights.
    weights = 1 / (scores.site.nunique() * scores.groupby('site').y.transform('size'))
    point = np.sum(weights * ((scores.y-scores.p0)**2 - (scores.y-scores.p1)**2))
    effect = 2 * weights * (scores.p1 - scores.p0)
    lo, hi = point, point
    for species, cap in missing_by_species.items():
        shifts = effect.loc[scores.Species.eq(species) & scores.y.eq(0)]
        lo += shifts[shifts < 0].nsmallest(int(cap)).sum()
        hi += shifts[shifts > 0].nlargest(int(cap)).sum()
    return lo, hi


if __name__ == '__main__':
    aus = australian_data()
    fl, caps = florida_data()
    aus_base = ['protection', 'side', 'protection_side', 'spat']
    fl_base = ['OFAV', 'PCLI', 'PSTR', 'log_size']
    rows = []
    for environment in (True, False):
        suffix = '_environment' if environment else '_no_environment'
        s, _ = validate(aus, 'Australia' + suffix, 'Site',
                        aus_base + (['fish_per_10'] if environment else []), 'Grazing')
        f, predictions = validate(fl, 'Florida' + suffix, 'site',
                                  fl_base + (['depth_m'] if environment else []), 'loss_per_10pp')
        print('Florida true survival gain bounds', suffix, alive_bounds(predictions, caps))
        rows.extend([s, f])
    micro = aus.loc[aus.spat.eq(0)]
    s, _ = validate(micro, 'Australia_microfragments', 'Site',
                    ['protection', 'side', 'protection_side', 'fish_per_10'], 'Grazing')
    rows.append(s)
    scores = pd.concat(rows, ignore_index=True)
    scores.to_csv(ROOT / 'heldout_sites.csv', index=False)
    print(scores.to_string(index=False))
    print(scores.groupby('study')[['baseline','with_marker','gain']].mean())
