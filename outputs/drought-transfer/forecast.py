"""Freeze both FPT forecasts before reading target outcomes. Usage: python forecast.py CACHE OUT."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

LOW, HIGH = .5, .9


def first_exit(values):
    for level in values:
        if not np.isfinite(level):
            return np.nan
        if level <= LOW:
            return 1.
        if level >= HIGH:
            return 0.
    return 0.


def steps(pines):
    data = []
    for t in pines.itertuples():
        prior = t.x
        for level in (t.y1, t.y2, t.y3):
            if not np.isfinite(level):
                break
            data.append((t.site,t.tree,t.year,t.age>=60,t.env,t.june,t.ante,level-prior))
            if not LOW < level < HIGH:
                break
            prior = level
    return pd.DataFrame(data, columns=['site','tree','year','older','env','june','ante','delta'])


def predict_risk(x, change, weight, resolution=300):
    order = np.argsort(change)
    delta, w = change[order], weight[order]
    loss = np.sum(w*np.maximum(-delta,0))
    gain = np.sum(w*np.maximum(delta,0))
    cross = np.sqrt(loss*gain)
    down, up = loss+cross, gain+cross
    if down == 0:
        zero = np.zeros(len(x))
        return zero, zero, zero, zero
    def cdf(z):
        ans = np.ones_like(z)
        neg = z<0
        ans[neg] = (down/(down+up))*np.exp(z[neg]/down)
        if up>0:
            ans[~neg] -= (up/(down+up))*np.exp(-z[~neg]/up)
        return ans
    cumulative = np.r_[0,np.cumsum(w)].clip(0,1)
    def tails(z):
        return cdf(LOW-z), cumulative[np.searchsorted(delta,LOW-z,side='right')]
    cuts = LOW-delta
    edges = np.unique(np.r_[np.linspace(LOW,HIGH,resolution+1),cuts[(cuts>LOW)&(cuts<HIGH)]])
    mid = (edges[:-1]+edges[1:])/2
    def transition(z, base_next, tail_next):
        qb,qt = tails(z)
        bins = np.diff(cdf(edges[None,:]-z[:,None]),axis=1)
        b = qb + np.einsum('ij,j->i',bins,base_next)
        t = qt + (1-qt)/(1-qb)*np.einsum('ij,j->i',bins,tail_next)
        return b,t
    b2,t2 = transition(mid,*tails(mid))
    b3,t3 = transition(x,b2,t2)
    return *tails(x), b3,t3


def main(cache,out,resolution=300):
    train=pd.read_csv(cache/'pine.csv')
    features=pd.read_csv(cache/'features.csv')
    assert train.part.eq('pine').all() and features.eid.is_unique
    assert not {'y1','y2','y3'}.intersection(features)
    source=steps(train)
    train['outcome']=[first_exit(v) for v in train[['y1','y2','y3']].to_numpy()]
    forecasts=[]
    for (site,year,older),g in features.groupby(['site','year',features.age.ge(60)]):
        t=g.iloc[0]
        a=source[source.site.ne(site) & source.older.eq(older) &
                 source.june.sub(t.june).abs().le(.5) & source.ante.sub(t.ante).abs().le(.5)]
        freq=train.loc[train.site.ne(site),'outcome'].mean()
        for mode, match in [('map_climate',a[a.env.eq(t.env)]),('climate',a)]:
            result=g.copy()
            counts=match.groupby(['site','year']).delta.transform('size')
            events=match[['site','year']].drop_duplicates()
            result['mode']=mode
            result['source_sites']=match.site.nunique()
            result['source_events']=len(events)
            ntree=len(match[['site','tree']].drop_duplicates())
            result['source_trees']=ntree
            result['source_steps']=len(match)
            result['source_list']='|'.join(sorted(match.site.unique()))
            result['freq3']=freq
            for col in ['base1','tail1','base3','tail3']:
                result[col]=np.nan
            if len(events)>=2 and ntree>=2:
                weights=1/counts.to_numpy()/len(events)
                assert np.isclose(weights.sum(),1)
                for col,probs in zip(['base1','tail1','base3','tail3'],
                                  predict_risk(g.x.to_numpy(),match.delta.to_numpy(),weights,resolution)):
                    assert np.all((probs>=-1e-12)&(probs<=1+1e-12))
                    result[col]=probs.clip(0,1)
            forecasts.append(result)
    p=pd.concat(forecasts,ignore_index=True)
    forecast_file=out/'predictions.csv'
    p.to_csv(forecast_file,index=False,float_format='%.12g')
    frozen={'sha256':hashlib.sha256(forecast_file.read_bytes()).hexdigest(),
            'rows':len(p),'pine_steps':len(source),'training_sites':train.site.nunique(),
            'resolution':resolution}
    (out/'freeze.json').write_text(json.dumps(frozen,indent=2),encoding='utf-8')
    print(frozen)


if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 300)
