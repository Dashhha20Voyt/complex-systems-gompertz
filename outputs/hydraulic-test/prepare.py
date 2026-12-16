"""One record per linked tree. Use only baseline neighbours for the environment."""
from pathlib import Path
import sys
import pandas as pd
from fetch import TRAIN, TEST, HERE

def extract(folder, state):
    plots = pd.read_csv(folder / f'{state}_PLOT.zip', dtype={'CN':str},
        usecols='CN MEASYEAR MEASMON REMPER UNITCD COUNTYCD PLOT'.split()).set_index('CN')
    trees = pd.read_csv(folder / f'{state}_TREE.zip',
        dtype={k:str for k in ('CN','PREV_TRE_CN','PLT_CN')},
        usecols='CN PREV_TRE_CN PLT_CN SUBP SPCD STATUSCD STANDING_DEAD_CD DIA CR TOTAGE'.split())
    trees = trees.join(plots, on='PLT_CN')
    standing_dead = trees.STATUSCD.eq(2) & trees.STANDING_DEAD_CD.eq(1)
    large = trees.DIA.ge(5) & (trees.STATUSCD.eq(1) | standing_dead)
    keys = [trees.PLT_CN, trees.SUBP]
    count = large.groupby(keys).transform('sum') - large.astype(int)
    dead = (large & standing_dead).groupby(keys).transform('sum')
    trees['standing'] = dead / count.clip(lower=1)
    prev = dict(zip(trees.CN, trees.PREV_TRE_CN))
    def root(x):
        for _ in range(50):
            parent = prev.get(x)
            if pd.isna(parent):
                return x
            x = parent
        raise ValueError('cycle')
    base = trees.loc[trees.MEASYEAR.ge(2000) & trees.STATUSCD.eq(1)
        & trees.TOTAGE.between(1,998) & trees.CR.between(1,100) & trees.DIA.gt(0)]
    follow = trees.loc[trees.PREV_TRE_CN.notna() & trees.STATUSCD.isin([1,2]),
        ['PREV_TRE_CN','STATUSCD','REMPER','MEASYEAR','MEASMON']]
    t = base.merge(follow,left_on='CN',right_on='PREV_TRE_CN',suffixes=('','2'))
    t['dt'] = t.REMPER2.fillna(t.MEASYEAR2-t.MEASYEAR+(t.MEASMON2-t.MEASMON).fillna(0)/12)
    t = t.loc[t.dt.between(8,12)].copy()
    assert not t.CN.duplicated().any()
    t['tree'] = t.CN.map(root)
    t = t.sort_values('MEASYEAR',kind='stable').drop_duplicates('tree').copy()
    t['cluster'] = state+'_'+t.UNITCD.astype(str)+'_'+t.COUNTYCD.astype(str)+'_'+t.PLOT.astype(str)
    t['state'] = state
    t['y'] = t.STATUSCD2.eq(2).astype(int)
    print(state,len(base),len(t),flush=True)
    return t['state cluster SPCD MEASYEAR TOTAGE CR DIA standing dt y'.split()], [state,len(base),len(t)]

if __name__ == '__main__':
    folder = Path(sys.argv[1])
    chunks, counts = zip(*(extract(folder,k) for k in TRAIN+TEST))
    pd.DataFrame(counts,columns=['state','baseline_rows','eligible_trees']).to_csv(HERE/'flow.csv',index=False)
    names = pd.read_csv(folder/'species13.csv',encoding='latin1',usecols=['SPCD','GENUS','SPECIES'])
    t = pd.concat(chunks).merge(names,on='SPCD',how='left',validate='m:1')
    t['species'] = t.GENUS+' '+t.SPECIES
    named = t.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+',na=False) & ~t.SPECIES.isin(['sp','spp'])
    t = t[named].rename(columns={'TOTAGE':'age'})
    assert t.standing.between(0,1).all()
    t.to_csv(folder/'reserve16.csv',index=False)

