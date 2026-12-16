"""Recalculate the interval extrema by enumerating vertices and verify geographic isolation."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
excluded=set(pd.read_csv(OUT/'excluded-plots.csv.gz').unit)
for tag in ['', '-expanded']:
    d=pd.read_csv(OUT/('panel'+tag+'.csv.gz'),dtype={'county':str})
    r=pd.read_csv(OUT/('results'+tag+'.csv'))
    assert not set(d.unit).intersection(excluded)
    assert set(d[d.geo=='C'].county).isdisjoint(d[d.geo=='V'].county)
    assert (d.lo<=d.hi).all()
    assert ((d.cell%2).eq(d.DIA.lt(10)) & (d.cell//2).eq(d.CR.lt(30))).all()
    assert (d.old.eq(d.BHAGE.ge(100)) & (d.BHAGE.between(20,49)|d.BHAGE.between(100,149))).all()
    assert (pd.to_datetime(d.date2)-pd.to_datetime(d.date)).dt.days.min()>=365
    for row in r.itertuples():
        g=d[d.state.eq(row.state)&d.weather.eq(row.weather)]
        c,v=g[g[row.split]=='C'],g[g[row.split]=='V']
        assert not c.duplicated(['unit','cell']).any()
        assert not v.duplicated(['unit','old']).any()
        q=[]
        for i,k in enumerate(['00','10','01']):
            s=c[c.cell.eq(i)]
            assert len(s)==getattr(row,'n'+k)
            q.append((s.lo.mean(),s.hi.mean()))
        if all(np.isfinite(q).ravel()):
            vals=[(b01-b00)-(41/14)*(b10-b00) for b00,b10,b01 in product(*q)]
            assert np.allclose([min(vals),max(vals)],[row.K_lo,row.K_hi])
        if row.n_young and row.n_old:
            vy,vo=v[v.old==0],v[v.old==1]
            assert np.allclose([vo.lo.mean()-vy.hi.mean(),vo.hi.mean()-vy.lo.mean()],[row.observed_lo,row.observed_hi])
        assert row.eligible==(min(row.n00,row.n10,row.n01,row.n_old,row.n_young)>=10)
    if not tag:
        assert len(d)==d.unit.nunique()==3850 and len(excluded)==2033
        assert d.lo.sum()==11 and d.hi.sum()==90
        assert sum(r.eligible&r.split.eq('geo'))==3
        assert set(r.loc[r.eligible,'forecast'])=={'unresolved'}
    else:
        wa=r[r.state.eq('WA') & r.weather.eq('ordinary')].iloc[0]
        assert (wa.n_young,wa.n_old,wa.young_possible,wa.old_possible)==(110,69,5,1)
        assert wa.u_lo>0 and wa.v_hi==0 and wa.fixed_hi<0
        assert wa.leave_C_K_hi>0 and wa.observed_lo<0<wa.observed_hi and wa.fixed_95_lo<0<wa.fixed_95_hi
        assert sum(r.eligible)==4
print('Checked split isolation, unique sites per denominator, trait definitions, event totals and independent enumeration of contrast extrema.')
