"""Recheck the separation of trees, outcomes, aggregate scores and FPT formula."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

cache,out=map(Path,sys.argv[1:3])
train=pd.read_csv(cache/'train.csv')
p=pd.read_csv(out/'predictions.csv')
observed=pd.read_csv(cache/'outcomes.csv').set_index('id').loc[p.id,['y1','y2','y3']]
assert set(train.id).isdisjoint(p.id) and train.id.is_unique and p.id.is_unique
for id_ in train.id:
    assert int(hashlib.sha256(('reserve-a1/'+id_).encode()).hexdigest(),16)%3!=0
for id_ in p.loc[p.part.eq('holdout'),'id']:
    assert int(hashlib.sha256(('reserve-a1/'+id_).encode()).hexdigest(),16)%3==0
assert set(train.site).isdisjoint(p.loc[p.part.eq('transfer'),'site'])
assert json.loads((out/'freeze.json').read_text())['prediction_sha256']==hashlib.sha256(
    (out/'predictions.csv').read_bytes()).hexdigest()

y=observed.to_numpy()
when=lambda v: np.where(v.any(axis=1),v.argmax(axis=1),4)
lo,hi,miss=when(y<=.5),when(y>=.9),when(~np.isfinite(y))
outcome=np.where((miss<lo)&(miss<hi),np.nan,(lo<hi).astype(float))
reported=pd.read_csv(out/'observed.csv').set_index('id').loc[p.id,'outcome']
np.testing.assert_equal(outcome,reported.to_numpy())
scores=pd.read_csv(out/'scores.csv')
for part in p.part.unique():
    mask=p.part.eq(part).to_numpy()&np.isfinite(outcome)
    for model in ['dynamics','personal','frequency','reserve_only']:
        s=scores[(scores.part==part)&(scores.group=='all')&(scores.model==model)].iloc[0]
        assert mask.sum()==s.known and outcome[mask].sum()==s.failed
        assert np.isclose(((p.loc[mask,model].to_numpy()-outcome[mask])**2).mean(),s.brier)

# Independent simulation of the assumed annual gains and losses; no equation
# from forecast.py is imported. Check each frozen probability against this law.
rng=np.random.default_rng(20261211)
n=80000
worst=0.
for t in p.itertuples(index=False):
    for pred,down,up in [(t.dynamics,t.loss,t.gain),(t.personal,t.own_loss,t.own_gain)]:
        cross=np.sqrt(up*down)
        plus=rng.exponential(up+cross,size=(n,3))
        minus=rng.exponential(down+cross,size=(n,3))
        path=t.x+np.cumsum(plus-minus,axis=1)
        actual=(when(path<=.5)<when(path>=.9)).mean()
        error=abs(actual-pred)
        assert error<=6*np.sqrt(pred*(1-pred)/n)+5/n
        worst=max(worst,error)
print('OK: split, prediction hash, all outcomes and aggregate scores; max simulation error',round(worst,5))
