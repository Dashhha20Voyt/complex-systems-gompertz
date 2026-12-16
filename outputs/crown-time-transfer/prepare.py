from pathlib import Path
import importlib.util
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
root = out.parents[1]
spec = importlib.util.spec_from_file_location('upstream', out.parent / 'observed-renewal/prepare.py')
upstream = importlib.util.module_from_spec(spec)
spec.loader.exec_module(upstream)
parts = []
for state in ['OR', 'WA']:
    base, _ = upstream.forest(root / 'work/g7src', state)
    sample = base.loc[base.SPCD.isin([122, 202]) & base.dt.between(9.5, 10.5)].copy()
    sample['start'] = (sample.z.astype(int) % 2).astype(int)
    sample['finish'] = np.where(sample.y.eq(1), 2, sample.end % 2)
    sample['band'] = np.searchsorted([50, 100, 150], sample.age, side='right')
    sample['alive_unscored'] = sample.y.eq(0) & sample.end.isna()
    parts.append(sample[['id','SPCD','cluster','MEASYEAR','MEASYEAR2','band','start','finish','alive_unscored','dt']])
panel = pd.concat(parts, ignore_index=True)
assert not panel.id.duplicated().any()
panel.to_csv(out / 'panel.csv.gz', index=False)
