"""Recompute the standardized risks and check sensitivity of the worm forecast."""
from collections import Counter
import json
import numpy as np
import pandas as pd
from predict import OUT, WORK, project


def main():
    f = pd.read_csv(WORK / 'features.csv')
    y = pd.read_csv(WORK / 'outcomes.csv')
    a, b = f[f.a], f[~f.a]
    assert set(a.unit).isdisjoint(b.unit) and set(a.id).isdisjoint(b.id)
    assert set(y.row) == set(b.row) and b[['z', 'end']].isna().all().all()
    b = b.merge(y, on='row', validate='one_to_one')
    results = pd.read_csv(OUT / 'comparison.csv')
    env = pd.read_csv(OUT / 'environment.csv')
    primary = results.query("variant == 'primary' and supported")
    for r in results[results.supported].itertuples():
        s = b[b.species == r.species].copy()
        s['cell'] = s.strict if r.variant == 'county' else s.env
        if r.variant == 'tight_time':
            s = s[s.dt.between(9.5, 10.5)]
        w = env[(env.species == r.species) & (env.variant == r.variant)].set_index('cell').w
        np.testing.assert_allclose(w.sum(), 1)
        s = s[s.cell.isin(w.index)]
        assert s.y.notna().sum() == r.B_known and s.y.sum() == r.deaths
        for i in range(1, r.groups + 1):
            rates = s[s.band == i].groupby('cell').y.mean().reindex(w.index)
            np.testing.assert_allclose(w @ rates, getattr(r, f'risk{i}'), equal_nan=True)
    # Resample whole group-A nematodes. A worm contributes its complete history.
    worm = a[a.species == 'Caenorhabditis elegans']
    unit, ids = pd.factorize(worm.unit)
    stats = np.zeros((len(ids), 4, 6))
    for u, row in zip(unit, worm.itertuples()):
        m, z = row.m, int(row.z)
        good = m - z.bit_count()
        v = stats[u, row.band - 1]
        v[:2] = [good, m]
        if pd.notna(row.end):
            end = int(row.end)
            v[2:] = [good, m-good, (end & ~z).bit_count(), (z & ~end).bit_count()]
    def profile(total):
        return np.stack([total[..., 0]/total[..., 1], total[..., 4]/total[..., 2],
                         total[..., 5]/total[..., 3]], axis=-1)
    original = profile(stats.sum(axis=0))
    ref = pd.read_csv(OUT / 'profiles.csv').query("variant=='small' and species=='Caenorhabditis elegans'")
    np.testing.assert_allclose(original, ref[['R', 'D', 'G']])
    rng = np.random.default_rng(1287)
    labels = Counter()
    for batch in range(20):
        weights = rng.exponential(size=(100, len(ids)))
        p = profile(np.einsum('bu,uak->bak', weights, stats))
        R, D, G = p.transpose(2, 0, 1)
        u = (1-R)*(1-G) + R*D
        for v in u:
            labels[project(2*np.log(v[:, None]), np.log(1.25))] += 1
    counts = dict(taxa=f.species.nunique(), subjects=f.id.nunique(), rows=len(f),
                  tree_test_subjects=int(primary.B_subjects.sum()),
                  tree_test_known=int(primary.B_known.sum()), tree_deaths=int(primary.deaths.sum()),
                  worm_forecast_bootstrap=dict(labels))
    (OUT / 'audit.json').write_text(json.dumps(counts, indent=2), encoding='utf-8')
    print(counts)


if __name__ == '__main__':
    main()
