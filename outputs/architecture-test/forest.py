"""Link nonoverlapping individuals to their first eligible forecast window."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
STATES = 'AZ UT NV NM CO ID WY MT'.split()

def link(folder, state):
    plot = pd.read_csv(folder/f'{state}_PLOT.zip',dtype={'CN':str},
                       usecols='CN MEASYEAR MEASMON REMPER UNITCD COUNTYCD PLOT'.split()).set_index('CN')
    tree = pd.read_csv(folder/f'{state}_TREE.zip',
                       dtype={k:str for k in ('CN','PREV_TRE_CN','PLT_CN')},
                       usecols='CN PREV_TRE_CN PLT_CN SPCD STATUSCD DIA CR WDLDSTEM TOTAGE'.split())
    tree = tree.join(plot,on='PLT_CN')
    prev = dict(zip(tree.CN,tree.PREV_TRE_CN))
    def root(x):
        for _ in range(50):
            above = prev.get(x)
            if pd.isna(above):
                return x
            x = above
        raise ValueError('cycle')
    alive = tree[tree.STATUSCD.eq(1)&tree.DIA.gt(0)&tree.CR.between(1,100)&tree.MEASYEAR.ge(2000)].copy()
    alive['ld'] = np.log(alive.DIA)
    alive['crown'] = alive.CR/100
    follow = tree[tree.STATUSCD.isin([1,2])&tree.PREV_TRE_CN.notna()].copy()
    follow['y'] = follow.STATUSCD.eq(2).astype(int)
    cols = ['PREV_TRE_CN','MEASYEAR','MEASMON','REMPER','y']
    paired = alive.merge(follow[cols],left_on='CN',right_on='PREV_TRE_CN',suffixes=('','_end'))
    paired['dt'] = paired.REMPER_end.fillna(paired.MEASYEAR_end-paired.MEASYEAR+
                                          (paired.MEASMON_end-paired.MEASMON).fillna(0)/12)
    paired = paired[paired.dt.between(8,12)].copy()
    assert paired.CN.is_unique
    paired['root'] = paired.CN.map(root)
    paired['cluster'] = state+'_'+paired.UNITCD.astype(str)+'_'+paired.COUNTYCD.astype(str)+'_'+paired.PLOT.astype(str)
    paired['state'] = state
    past = alive.set_index('CN')[['ld','crown','MEASYEAR','MEASMON','SPCD']]
    paired = paired.join(past.add_suffix('_past'),on='PREV_TRE_CN')
    gap = paired.REMPER.fillna(paired.MEASYEAR-paired.MEASYEAR_past+
                               (paired.MEASMON-paired.MEASMON_past).fillna(0)/12)
    paired['history'] = gap.between(8,12)&paired.SPCD.eq(paired.SPCD_past)
    paired['gap'] = gap
    for var in ['ld','crown']:
        change = (paired[var]-paired[var+'_past'])/gap.where(gap>0)
        paired[var+'_gain'] = change.clip(lower=0)
        paired[var+'_loss'] = (-change).clip(lower=0)
    return paired.sort_values('MEASYEAR',kind='stable')

def main(folder):
    names = pd.read_csv(folder/'species13.csv',encoding='latin1',usecols=['SPCD','GENUS','SPECIES','WOODLAND'])
    names['species'] = names.GENUS+' '+names.SPECIES
    names = names[names.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+',na=False)&~names.SPECIES.isin(['sp','spp'])]
    frames,counts = [],[]
    for state in STATES:
        g = link(folder,state).merge(names,on='SPCD',validate='m:1')
        indices = {'history':g.history, 'stems':g.WOODLAND.eq('Y')&g.WDLDSTEM.gt(0)}
        for group,mask in indices.items():
            z = g[mask].drop_duplicates('root').copy()
            z['sample'] = group
            z['log_stems'] = np.log(z.WDLDSTEM.where(z.WDLDSTEM.gt(0)))
            cols = 'state cluster species sample y dt ld crown log_stems gap TOTAGE MEASYEAR ld_gain ld_loss crown_gain crown_loss'.split()
            frames.append(z[cols])
            counts.append(dict(state=state,sample=group,n=len(z),species=z.species.nunique(),plots=z.cluster.nunique()))
        print(counts[-2:],flush=True)
    pd.DataFrame(counts).to_csv(ROOT/'forest_flow.csv',index=False)
    pd.concat(frames,ignore_index=True).to_csv(folder/'forest17.csv',index=False)

if __name__=='__main__':
    main(Path(sys.argv[1]))

