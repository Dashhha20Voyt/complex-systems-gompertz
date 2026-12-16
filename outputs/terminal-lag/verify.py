"""Check convolution directly with pairs of individuals and verify field totals."""
import numpy as np
import pandas as pd
from animals import OUT,load

for species in ['fly','worm']:
    g,start,step=load(species)
    conditions=pd.read_csv(OUT/'environment.csv')
    use=conditions[(conditions.rotation==0)&conditions.species.eq(species)&conditions.eligible]
    saved=pd.read_csv(OUT/'animal_curves.csv')
    grid=start+step*np.arange(8);all_surv=[]
    for row in use.itertuples():
        h=g[g.cell.eq(row.env)]
        a,m,v=[h[h.fold.eq(i)] for i in range(3)]
        assert set(a.id).isdisjoint(m.id) and set(m.id).isdisjoint(v.id) and set(a.id).isdisjoint(v.id)
        detected=a[np.isfinite(a.U)]
        durations=(detected['T']-detected.U).clip(lower=0).to_numpy()
        times=np.round((m.U.to_numpy()[:,None]+durations[None,:]).ravel(),8)
        all_surv.append(np.stack([np.array([(vals>t).mean() for t in grid]) for vals in
            [times,m.U.to_numpy(),a['T'].to_numpy(),v['T'].to_numpy()]]))
    avg=np.mean(all_surv,axis=0)
    risks=1-avg[:,1:]/avg[:,:-1]
    for j,key in enumerate(['lag','immediate','donor_deaths','validation']):
        reported=saved[saved.species.eq(species)&saved.rotation.eq(0)&saved.env.eq('all')&saved.method.eq(key)].sort_values('age').risk
        np.testing.assert_allclose(risks[j],reported)
    if species=='fly':
        assert np.isfinite(g.U).sum()==476 and g.U.lt(g['T']).sum()==236
p=pd.read_csv(OUT/'plant_coverage.csv').query("scope=='all'").iloc[0]
leaf=pd.read_csv(OUT/'leaf_censuses.csv')
assert p.hits==0 and leaf.dead.sum()==p.deaths==64 and leaf.zero_leaves.sum()==leaf.dead_next_when_zero.sum()==7
print('Independent pairwise checks passed for all ages and all four models; field denominators agree.')
trees=pd.read_csv(OUT/'tree_times.csv')
assert (trees.n==209).all() and (trees.registered_deaths==130).all() and (trees.end_alive==79).all()
assert trees.median_detection_day.min()==302 and trees.median_detection_day.max()==310
tr=pd.read_csv(OUT/'tree_conditions.csv')
dip=tr[tr.Family.eq('Dipterocarpaceae')].groupby('mortality').n.sum()
assert dip['Died']==58 and dip['Survived']==1
t=pd.read_csv(OUT/'leaf_transfer.csv').pivot(index=['block','competition'],columns='age',values=['pred','observed'])
assert ((t.pred.old>t.pred.young)==(t.observed.old>t.observed.young)).sum()==5 and len(t)==6
print('Tree follow-up, family totals and the six exploratory leaf comparisons agree.')
