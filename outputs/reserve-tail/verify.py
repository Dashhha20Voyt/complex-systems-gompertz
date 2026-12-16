"""Verify the frozen baseline, scores, uncertainty and new three-step recursion."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from predict import LOW,HIGH,Kernel,collect

cache,out=map(Path,sys.argv[1:3])
assert hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest()==json.loads((out/'freeze.json').read_text())['sha256']
original=next(f for f in (out/'upstream'/'previous_predictions.csv',out.parent/'reserve-forecast'/'predictions.csv') if f.exists())
assert hashlib.sha256(original.read_bytes()).hexdigest()=='2165ffce21050bc07fed46fa421f281164cb46a37a6b957b1bd9ef73758e03db'
old=pd.read_csv(original).set_index('id')
p=pd.read_csv(out/'predictions.csv')
full=p[p.drop_train_site.eq('none')].set_index('id')
t=pd.read_csv(cache/'train.csv')
y=pd.read_csv(cache/'outcomes.csv').set_index('id')
assert len(t)==40 and len(full)==138 and set(t.id).isdisjoint(full.index)
assert full.index.is_unique and set(full.index)==set(y.index)==set(old.index)
np.testing.assert_allclose(full.old3,old.loc[full.index,'dynamics'],atol=2e-12,rtol=0)
np.testing.assert_allclose(full.reserve3,old.loc[full.index,'reserve_only'],atol=2e-12,rtol=0)
assert all(len(g)==len(full) for _,g in p.groupby('drop_train_site'))

changes=collect(t)
max_mc=0.
max_refinement=0.
rng=np.random.default_rng(18623)
for (env,older),g in full.groupby(['env',full.age.ge(60)]):
    delta=changes.loc[changes.env.eq(env)&changes.older.eq(older),'delta'].to_numpy()
    _,_,_,fine=Kernel(delta,1200).forecast(g.x.to_numpy())
    max_refinement=max(max_refinement,np.max(abs(fine-g.tail3)))
    down=np.maximum(-delta,0.).mean()
    up=np.maximum(delta,0.).mean()
    d=down+np.sqrt(down*up)
    r=up+np.sqrt(down*up)
    for row in g.itertuples():
        assert abs(np.mean(delta<=LOW-row.x)-row.tail1)<1e-12
        # Independent simulation: use an observed step for the failure decision.
        # If it survives, draw a former-model step by rejection sampling.
        trials=40000
        state=np.full(trials,row.x)
        fails=0
        for _ in range(3):
            dead=rng.choice(delta,size=len(state))<=LOW-state
            fails+=dead.sum()
            state=state[~dead]
            remaining=np.arange(len(state))
            next_state=np.empty(len(state))
            while len(remaining):
                proposed=state[remaining]+rng.exponential(r,len(remaining))-rng.exponential(d,len(remaining))
                ok=proposed>LOW
                next_state[remaining[ok]]=proposed[ok]
                remaining=remaining[~ok]
            state=next_state[next_state<HIGH]
        error=abs(fails/trials-row.tail3)
        assert error<=6*np.sqrt(row.tail3*(1-row.tail3)/trials)+5/trials
        max_mc=max(max_mc,error)
assert max_refinement<.00005
scores=pd.read_csv(out/'scores.csv')
y=y.loc[full.index]
dates=np.arange(1,4)
for h in (1,3):
    x=y[['y1','y2','y3']].to_numpy()[:,:h]
    def time(condition):
        return np.min(np.where(condition,dates[:h],h+1),axis=1)
    low,high,missing=time(x<=LOW),time(x>=HIGH),time(np.isnan(x))
    ob=np.where(missing<np.minimum(low,high),np.nan,(low<high).astype(float))
    for s in scores[scores.years.eq(h)].itertuples():
        mask=(full.part==s.part)&np.isfinite(ob)
        if s.group!='all':
            mask &= full.env.eq(s.group)
        assert s.known==mask.sum() and ob[mask].sum()==s.failed
        assert abs(((ob[mask]-full.loc[mask,s.model])**2).mean()-s.brier)<1e-12
checks=dict(individual_forecasts=len(full),max_probability_change_doubled_grid=float(max_refinement),
            max_abs_simulation_error=float(max_mc),simulation_paths_per_tree=trials,
            baseline_matched=True,outcomes_and_scores_matched=True)
(out/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
print(checks)
