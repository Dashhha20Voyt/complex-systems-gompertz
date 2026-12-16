"""Reconcile raw individuals, timing flags, partial-identification witnesses and reported errors."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
def read(name):return pd.read_csv(OUT/(name+'.csv'))

ages=read('animal_age_bands').query("cell=='pooled_descriptive'")
fly=ages.query("species=='fly'")
worm=ages.query("species=='worm'")
assert (fly.deaths.sum(),fly.first_markers.sum(),fly.marker_before_death.sum())==(1701,476,236)
assert (worm.deaths.sum(),worm.first_markers.sum(),worm.deaths_without_marker.sum())==(922,874,48)
assert np.all(fly.first_markers[fly.left>=14]<=fly.risk_set[fly.left>=14])
machine=read('machine_detection').query("grid=='days' & cell=='pooled_descriptive'")
assert machine.manual_events.sum()==463 and machine.same_bin.sum()==189 and machine.no_machine_event.sum()==1
assert (machine.manual_events==machine[['same_bin','machine_earlier','machine_later','no_machine_event']].sum(axis=1)).all()
assert machine.machine_only_in_bin.sum()==273

raw=ROOT/'work/data32/plant.csv'
assert hashlib.sha256(raw.read_bytes()).hexdigest()=='589c77639ae22d6d15a03302ed80b1eeaf58753d4d7ebe1b894702684a480ef9'
g=pd.read_csv(raw).query('Individual!=90')
hits=g[g.Mortality.eq('alive') & g['Total Leaf #'].eq(0)]
for _,row in hits.iterrows():
    at=g[(g.Individual==row.Individual)&(g.Month==row.Month+1)]
    assert len(at)==1 and at.Mortality.iloc[0]=='dead'
p=read('plant_age_by_visit').query("cell=='pooled_descriptive'")
assert len(hits)==p.markers.sum()==7 and p.deaths.sum()==64
assert ((p.minimum_optional<=p.minimum_obligatory)&(p.minimum_obligatory<=p.maximum_either)).all()
pl=read('plant_transfer').pivot(index=['competition','block'],columns='age',values=['predicted','observed'])
assert (pl.observed.old>pl.observed.young).sum()==6 and (pl.predicted.old>pl.predicted.young).sum()==5

curves=read('forecasts')
perf=read('performance')
bounds=read('fly_bounds')
for (rot,name),h in read('fly_compatible_profiles').groupby(['rotation','profile']):
    h=h.sort_values('age')
    assert h.feasible.all() and h.unseen_survival_mass.min()>=0 and h.unseen_survival_mass.max()<=h.missing_mass.iloc[0]+1e-10
    assert np.diff(h.unseen_survival_mass).max()<=1e-10
    rates=1-h.total_survival.to_numpy()[1:]/h.total_survival.to_numpy()[:-1]
    b=bounds[bounds.rotation==rot].sort_values('left').iloc[:4]
    assert np.all((b.lower<=rates)&(rates<=b.upper))
    for cell,c in curves.query("species=='fly' & method=='delay' & rotation==@rot & cell!='equal_environments'").groupby('cell'):
        miss=read('test_groups').query("species=='fly' & cell==@cell & rotation==@rot").missing_mass.iloc[0]
        a=c.sort_values('left').iloc[:5].survival_left.to_numpy()-miss
        s=a+h.unseen_survival_mass.to_numpy()*miss/h.missing_mass.iloc[0]
        assert s.min()>=-1e-8 and s.max()<=1+1e-8 and np.diff(s).max()<=1e-8
for (sp,rot),g in curves.query("cell=='equal_environments'").groupby(['species','rotation']):
    compare=g.pivot(index='left',columns='method',values='risk').iloc[:4]
    errors=(compare.sub(compare.observed,axis=0)).abs().mean(axis=0)
    target=perf.query("species==@sp & rotation==@rot & window=='early'").set_index('method')
    assert np.allclose(errors,target.loc[errors.index,'mae'])
print('Verified age totals, chronological exclusions, direct machine detections, plant bounds, all nine fly witnesses in every contributing stratum, and age-window forecast errors.')
