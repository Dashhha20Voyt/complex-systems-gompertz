"""Audit an external PSII threshold, preserving interval censoring and field conditions."""
import hashlib
import numpy as np
import pandas as pd
from animals import ROOT, OUT

F0=.33*.8
if __name__=='__main__':
    path=ROOT/'work/data32/plant.csv'
    g=pd.read_csv(path)
    original=g.Individual.nunique()
    g=g[~g.Individual.eq(90)].copy()
    assert not g.duplicated(['Individual','Month']).any()
    rows=[];episodes=[]
    for ident,h in g.groupby('Individual'):
        h=h.sort_values('Month')
        dead=h.loc[h.Mortality.eq('dead'),'Month']
        alive=h[h.Mortality.eq('alive')]
        assert dead.empty or alive.Month.max()<dead.min()
        f=alive.loc[alive['Fv/Fm'].notna(),['Month','Fv/Fm']]
        hits=f.loc[f['Fv/Fm']<F0,'Month']
        above=f.loc[f['Fv/Fm']>=F0,'Month']
        d=np.nan if dead.empty else dead.min()
        bound=np.nan if dead.empty or above.empty else d-above.max()
        first=h.iloc[0];key=dict(age=first.Age,block=first.Block[0],competition=first['Competition Treatment'])
        rows.append(dict(id=ident,**key,n_F=len(f),min_F=f['Fv/Fm'].min(),marker=int(len(hits)>0),
                    observed_death=int(len(dead)>0),last_alive=alive.Month.max(),first_dead=d,
                    measured_before_death=int(len(dead)>0 and len(f)>0),conditional_lag_bound_months=bound))
        for rec in f.itertuples(index=False,name=None):
            episodes.append(dict(**key,month=rec[0],F=rec[1],hit=int(rec[1]<F0)))
    p=pd.DataFrame(rows)
    def totals(h):
        return dict(n=len(h),readings=h.n_F.sum(),with_reading=h.n_F.gt(0).sum(),hits=h.marker.sum(),
              deaths=h.observed_death.sum(),death_with_reading=h.measured_before_death.sum(),
              last_read_within_1m=h.conditional_lag_bound_months.le(1).sum(),
              last_read_within_2m=h.conditional_lag_bound_months.le(2).sum(),min_F=h.min_F.min())
    stats=[dict(scope='all',**totals(p))]
    for key,h in p.groupby(['age','competition']):
        stats.append(dict(scope='group',age=key[0],competition=key[1],**totals(h)))
    for key,h in p.groupby(['age','competition','block']):
        stats.append(dict(scope='cell',age=key[0],competition=key[1],block=key[2],**totals(h)))
    pd.DataFrame(stats).to_csv(OUT/'plant_coverage.csv',index=False)
    pd.DataFrame(episodes).groupby(['age','competition','block','month']).agg(
        readings=('F','size'),minimum=('F','min'),mean=('F','mean'),threshold_hits=('hit','sum')).to_csv(OUT/'plant_visits.csv')
    p.dropna(subset=['conditional_lag_bound_months']).groupby(['age','competition','conditional_lag_bound_months']).size().rename('n').to_csv(OUT/'plant_lag_bounds.csv')
    print(original, 'original plants;', totals(p), 'input sha256',hashlib.sha256(path.read_bytes()).hexdigest())
