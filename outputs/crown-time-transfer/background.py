"""Sensitivity to retaining a shared baseline killing rate in the published clock test."""
import contextlib
import io
from pathlib import Path
import runpy

import numpy as np
import pandas as pd
from scipy.linalg import expm, logm

out = Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    prior = runpy.run_path(str(out / 'test.py'))


def evaluate(training, validation):
    source = prior['donor_matrix'](training[0])
    target_loss = prior['rates'](training[1])[0]
    alpha, _, scaled = prior['fit_clock'](source, target_loss)
    if isinstance(scaled, str):
        return {}
    low, high = np.sort(np.linalg.eigvals(source).real)
    # Logarithm of the two-live-state transition block, per census interval.
    projector = (source-low*np.eye(2))/(high-low)
    generator = np.log(low)*np.eye(2) + np.log(high/low)*projector
    killing = -generator.sum(axis=1)
    c_max = min(killing)
    shares = validation[1,:,0] / validation[1,:,0].sum()
    observed = shares @ prior['rates'](validation[1])[2]
    no_clock = 1 - shares @ source.sum(axis=1)
    clock = 1 - shares @ scaled.sum(axis=1)
    corrected = np.exp(-(1-alpha)*c_max)*scaled
    preserved = 1 - shares @ corrected.sum(axis=1)
    # Literal alternative: retain both pine killing rates and scale only the
    # reversible live transitions, keeping the originally fitted alpha fixed.
    live_generator = generator + np.diag(killing)
    transitions_only = expm(alpha*live_generator-np.diag(killing))
    transitions_only_death = 1 - shares @ transitions_only.sum(axis=1)
    assert np.allclose(corrected/corrected.sum(axis=1)[:,None],
                       scaled/scaled.sum(axis=1)[:,None])
    return {'alpha':alpha,'d_good':killing[0],'d_poor':killing[1],'c_max':c_max,
            'good_has_lower_rate':int(killing[0]<=killing[1]),'observed':observed,
            'scale_all':clock,'max_shared_component':preserved,'unchanged_pine':no_clock,
            'only_live_transitions':transitions_only_death,
            'loss_only_live_transitions':transitions_only[0,1]/transitions_only[0].sum(),
            'signed_error_shared':preserved-observed,
            'absolute_error_gain_over_clock':abs(clock-observed)-abs(preserved-observed),
            'absolute_error_gain_over_pine':abs(no_clock-observed)-abs(preserved-observed)}


tr, va = prior['train_data'], prior['test_data']
ref = prior['donor_matrix'](tr.sum(axis=0)[0])
point = evaluate(tr.sum(axis=0), va.sum(axis=0))
assert np.isclose(point['scale_all'], prior['point']['mortality_pred'])
q = logm(ref)
q2 = point['alpha']*(q+point['c_max']*np.eye(2))-point['c_max']*np.eye(2)
shares = va.sum(axis=0)[1,:,0]
assert np.isclose(1 - np.average(expm(q2).sum(axis=1), weights=shares),
                  point['max_shared_component'])
rng = np.random.default_rng(20261215)
draws = []
for _ in range(2000):
    t = tr[rng.integers(len(tr), size=len(tr))].sum(axis=0)
    v = va[rng.integers(len(va), size=len(va))].sum(axis=0)
    draws.append(evaluate(t,v))
assert all(draws)
summary = pd.DataFrame({'estimate':pd.Series(point)}).join(pd.DataFrame(draws).quantile([.025,.975]).T)
summary.to_csv(out/'background.csv')
print(summary.round(4).to_string())
