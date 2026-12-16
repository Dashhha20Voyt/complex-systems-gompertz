"""Independent arithmetic and provenance checks. python verify.py CACHE OUT"""
import csv
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean
import numpy as np
import pandas as pd
from forecast import predict_risk,steps


def main(cache,out):
    p=pd.read_csv(out/'predictions.csv')
    labels=pd.read_csv(cache/'labels.csv').set_index('eid')
    monthly=pd.read_csv(out/'monthly_spei3.csv',parse_dates=['month'])
    annual=pd.read_csv(out/'annual_climate.csv')
    site=pd.read_csv(out/'site_registry.csv').set_index('site')
    source=pd.read_csv(cache/'pine.csv')
    source_steps=steps(source)
    forecast=p[(p['mode']=='map_climate')&(p.part=='external')&p.base3.notna()]
    assert set(forecast.source_list)=={'SHS'} and site.loc[site.part=='external','distance_su_km'].min()>50
    data=p[['eid','part','site','tree','year']].drop_duplicates()
    assert data.eid.is_unique
    for _,g in data.groupby(['site','tree']):
        assert np.all(np.diff(np.sort(g.year))>3)
    for _,g in monthly.groupby(['cell_lon','cell_lat']):
        pivot=g.pivot(index='month',columns='site',values='spei3').iloc[2:].to_numpy()
        assert np.isfinite(pivot).all() and (pivot==pivot[:,:1]).all()
    for name,g in annual.groupby('site'):
        values=monthly[monthly.site==name].set_index('month').spei3
        for r in g.itertuples():
            end=pd.Timestamp(r.year,6,1)
            pre=values.loc[end-pd.DateOffset(months=12):end-pd.DateOffset(months=1)].to_numpy()
            assert len(pre)==12 and abs(r.ante-sum(max(0,-v) for v in pre)/12)<1e-10
            assert r.event==(values[end]<=-1 and values[pd.Timestamp(r.year-1,6,1)]>-1)
    annual.set_index(['site','year'],inplace=True)
    between={}
    for site_id,g in forecast.groupby('site'):
        byyear=defaultdict(list)
        for r in g.itertuples():
            row=labels.loc[r.eid]
            outcome=0
            for value in [row.y1,row.y2,row.y3]:
                if pd.isna(value):
                    outcome=None
                    break
                if value<=.5 or value>=.9:
                    outcome=int(value<=.5)
                    break
            if outcome is not None:
                byyear[r.year].append((r.base3-r.tail3)*(r.base3+r.tail3-2*outcome))
        between[site_id]=mean(mean(x) for x in byyear.values())
    score=pd.read_csv(out/'scores.csv')
    primary=score[(score.part=='external')&(score['mode']=='map_climate')&(score.minimum_source_sites==1)].iloc[0]
    assert abs(mean(between.values())-primary.gain3)<1e-12
    # Refine the integration mesh and independently count one-step events
    # using explicit, equal weighting of site-years on a fixed sample.
    err=0.;test=p[p.base3.notna()].sample(48,random_state=912)
    for t in test.itertuples():
        a=source_steps[source_steps.site.ne(t.site)&source_steps.older.eq(t.age>=60)&
                source_steps.june.sub(annual.loc[(t.site,t.year),'june']).abs().le(.5)&
                source_steps.ante.sub(annual.loc[(t.site,t.year),'ante']).abs().le(.5)]
        if t.mode=='map_climate':
            a=a[a.env.eq(t.env)]
        ev=a.groupby(['site','year'])
        w=1/ev.delta.transform('size').to_numpy()/ev.ngroups
        assert a.site.nunique()==t.source_sites and ev.ngroups==t.source_events
        q=sum(float((g.delta<=.5-t.x).mean()) for _,g in ev)/ev.ngroups
        assert abs(q-t.tail1)<1e-10
        _,_,b,e=predict_risk(np.array([t.x]),a.delta.to_numpy(),w,1000)
        err=max(err,abs(b[0]-t.base3),abs(e[0]-t.tail3))
    assert err<.0001
    available=0
    for r in pd.read_csv(out/'noaa_sources.csv').itertuples():
        f=cache/(r.site+'.txt')
        if f.exists():
            assert hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256
            assert 'TSDU' in f.read_text(encoding='utf-8-sig',errors='replace')[:12000]
            available+=1
    result=dict(target_trees=int(primary.trees),site_level_gain=mean(between.values()),
                fine_mesh_checks=len(test),max_absolute_probability_difference=err,
                station_files_verified=available,dry_calendar_rows_verified=len(annual),
                original_predictions_sha256=hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest())
    (out/'checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(result)


if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
