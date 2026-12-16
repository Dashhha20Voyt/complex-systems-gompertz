"""Rebuild unmasked baseline states from the original public records."""
from pathlib import Path
import sys
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
WORK = ROOT / 'work/lethal-combinations'
WORK.mkdir(exist_ok=True, parents=True)
sys.path.insert(0, str(OUT.parent / 'three-criteria'))
import prepare as prior

if __name__ == '__main__':
    panels = []
    for region, states in [('OR-WA', ('OR','WA')), ('ID-MT', ('ID','MT'))]:
        forests = []
        for state in states:
            g = prior.forest(state)
            shade = ((g.z.astype(int) // 2) % 2).astype(str)
            for col in ['env','strict']:
                g[col] += '/shade' + shade
            for col in ['z','end']:
                v = g[col].fillna(0).astype(int)
                g[col] = (v%2 + 2*(v//4)).where(g[col].notna())
            forests.append(g)
        p = prior.finish(pd.concat(forests, ignore_index=True), 2)
        panels.append(p.assign(region=region))
        print(region,len(p),flush=True)
    for fn in [prior.herb, prior.worms, prior.mice]:
        panels.append(fn().assign(region='experiment'))
    data = pd.concat(panels, ignore_index=True)
    assert data.row.is_unique
    assert set(data[data.a].unit).isdisjoint(data[~data.a].unit)
    data.to_pickle(WORK / 'panel.pkl')
