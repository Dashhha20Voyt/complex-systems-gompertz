"""Recompute joint frequencies, independence controls and survival witnesses by age."""
import json
import numpy as np
import pandas as pd
from panels import OUT,WORK

if __name__=='__main__':
    g=pd.read_pickle(WORK/'panel.pkl')
    curves=pd.read_csv(OUT/'curves.csv')
    combos=pd.read_csv(OUT/'combinations.csv')
    env=pd.read_csv(OUT/'environment.csv')
    tests=pd.read_csv(OUT/'tests.csv')
    assert set(g[g.a].unit).isdisjoint(g[~g.a].unit)
    assert g.row.is_unique
    for (region,sp,v),h in combos.groupby(['region','species','variant']):
        w=env[(env.region==region)&(env.species==sp)&(env.variant==v)].set_index('cell').w
        x=g[(g.species==sp)&(g.region==region)].copy()
        x['cell']=x.strict if v=='county' else x.env
        x=x[x.cell.isin(w.index)]
        a=x[x.a]; b=x[~x.a]
        r=tests[(tests.species==sp)&(tests.region==region)&(tests.variant==v)].iloc[0]
        assert b.y.notna().sum()==r.B_known and b.y.sum()==r.deaths
        for row in h.itertuples():
            subset=b[(b.z.astype(int)&row.mask)==row.mask]
            assert row.survived==subset.y.eq(0).sum() and row.died==subset.y.eq(1).sum()
            assert row.survived+row.died+row.unknown==len(subset)
            if not row.full:continue
            c=curves[(curves.region==region)&(curves.species==sp)&(curves.variant==v)&curves.full]
            for age in c.itertuples():
                av=a[a.band==age.band]
                state=av.assign(joint=av.z.eq(row.mask)).groupby('cell').joint.mean()
                np.testing.assert_allclose(w@state.loc[w.index],age.joint)
                product=pd.Series(1.,index=w.index)
                for bit in range(int(av.m.iloc[0])):
                    on=av.assign(hit=(av.z.astype(int)&(1<<bit))>0).groupby('cell').hit.mean()
                    product*=on.loc[w.index]
                np.testing.assert_allclose(w@product,age.independent)
    s=tests[(tests.variant=='main')&(tests.support=='main')&(tests.groups==4)]
    scored=s.dropna(subset=['joint_error','independent_error'])
    matched=combos[(combos.variant=='main')&(combos.support=='main')&combos.full]
    key=dict(four_band_panels=len(s),full_forecasts=int(s.joint_class.ne('unclear').sum()),
        independent_forecasts=int(s.independent_class.ne('unclear').sum()),
        full_observed=int((matched.died+matched.survived>0).sum()),full_with_survivor=int((matched.survived>0).sum()),
        shared_shape_error_panels=len(scored),joint_better=int((scored.joint_error<scored.independent_error).sum()),
        joint_mean_error=scored.joint_error.mean(),ind_mean_error=scored.independent_error.mean())
    fir=pd.read_csv(OUT/'fir_validation.csv'); assert (fir.both==fir.deaths+fir.survivors+fir.missing).all()
    tc=pd.read_csv(OUT/'timing_curves.csv')
    t=tc[tc.conditions.eq('all')&tc.age.notna()].pivot(index='age',columns='marker',values='probability')
    np.testing.assert_allclose(t['joint'],t['residual'])
    assert (t.death.diff().dropna()>0).all()
    (OUT/'audit.json').write_text(json.dumps(key,indent=2),encoding='utf-8')
    print(key)
