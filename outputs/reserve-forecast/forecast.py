"""Fit on source trees and write predictions without access to test outcomes."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import gammaincc

LOW, HIGH = .5, .9


def first_exit(values):
    for level in values:
        if not np.isfinite(level):
            return np.nan
        if level<=LOW:
            return 1.
        if level>=HIGH:
            return 0.
    return 0.


def risk(x, loss, gain):
    """Three annual observations; two exponential step components, two exits."""
    assert LOW<x<HIGH and min(loss,gain)>=0
    cross=math.sqrt(loss*gain)
    d,r=loss+cross,gain+cross
    if d==0:
        return 0.
    if r==0:
        return float(gammaincc(3,(x-LOW)/d))
    wd=d/(d+r)
    wu=r/(d+r)

    def once(y):
        return wd*math.exp(-(y-LOW)/d)

    def twice(y):
        # Integral of the one-step risk over positions inside the two barriers.
        tail=-math.expm1(-(HIGH-y)*(1/d+1/r))
        return once(y)*(1+(y-LOW)/(d+r)+wd*wu*tail)

    down=quad(lambda u: math.exp(-u)*twice(x-d*u),
              0,min(40.,(x-LOW)/d),epsabs=1e-12)[0]
    up=quad(lambda u: math.exp(-u)*twice(x+r*u),
            0,min(40.,(HIGH-x)/r),epsabs=1e-12)[0]
    result=once(x)+wd*down+wu*up
    assert 0<=result<=1
    return result


def fit(train):
    steps=[]
    outcomes=[]
    for t in train.itertuples(index=False):
        future=(t.y1,t.y2,t.y3)
        outcomes.append(first_exit(future))
        last=t.x
        for val in future:
            if not np.isfinite(val):
                break
            change=val-last
            steps.append(dict(id=t.id, env=t.env, older=t.age>=60,
                              loss=max(0.,-change), gain=max(0.,change)))
            if val<=LOW or val>=HIGH:
                break
            last=val
    step=pd.DataFrame(steps)
    rates=[]

    def add(key, data):
        rates.append(dict(key=key,steps=len(data),trees=data.id.nunique(),
                          loss=data.loss.mean(),gain=data.gain.mean()))
    add('all',step)
    for env,g in step.groupby('env'):
        add(env,g)
        for older,b in g.groupby('older'):
            add(f'{env}/{older}',b)
    outcomes=pd.Series(outcomes,index=train.index)
    by_band=outcomes.groupby(train.x.ge(.7)).mean()
    return pd.DataFrame(rates).set_index('key'),float(outcomes.mean()),by_band


def main(cache,out):
    train=pd.read_csv(cache/'train.csv')
    candidates=pd.read_csv(cache/'predictors.csv')
    assert set(train.id).isdisjoint(candidates.id) and train.part.eq('train').all()
    assert not {'y1','y2','y3'}.intersection(candidates)
    rates,freq,by_band=fit(train)
    pred=[]
    for t in candidates.itertuples(index=False):
        key=f'{t.env}/{t.age>=60}'
        if key not in rates.index:
            key=t.env if t.env in rates.index else 'all'
        s=rates.loc[key]
        changes=np.diff([t.pre4,t.pre3,t.pre2,t.pre1])
        own_loss=np.maximum(-changes,0.).mean()
        own_gain=np.maximum(changes,0.).mean()
        band=by_band.get(t.x>=.7,np.nan)
        pred.append(dict(id=t.id,part=t.part,site=t.site,age=t.age,env=t.env,year=t.year,
                         x=t.x,margin=t.x-LOW,rate_key=key,
                         loss=s.loss,gain=s.gain,own_loss=own_loss,own_gain=own_gain,
                         dynamics=risk(t.x,s.loss,s.gain),
                         personal=risk(t.x,own_loss,own_gain),frequency=freq,
                         reserve_only=band if np.isfinite(band) else freq))
    pd.DataFrame(pred).to_csv(out/'predictions.csv',index=False)
    rates.to_csv(out/'rates.csv')
    record={'train_trees':len(train),'train_frequency':freq,
            'prediction_sha256':hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest()}
    (out/'freeze.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
    print(record)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:3]))
