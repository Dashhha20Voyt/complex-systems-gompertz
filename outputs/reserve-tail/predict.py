"""Fit on train.csv and freeze forecasts using predictors.csv only."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
UPSTREAM=next(p for p in (HERE/'upstream',HERE.parent/'reserve-forecast') if (p/'forecast.py').exists())
sys.path.insert(0,str(UPSTREAM))
from forecast import LOW,HIGH,first_exit,risk


def collect(train):
    rows=[]
    for t in train.itertuples(index=False):
        x=t.x
        for year,y in enumerate((t.y1,t.y2,t.y3),1):
            if not np.isfinite(y):
                break
            rows.append(dict(tree=t.id,site=t.site,env=t.env,older=t.age>=60,
                             year_after=year,prior=x,delta=y-x,crossed=y<=LOW))
            if not LOW<y<HIGH:
                break
            x=y
    return pd.DataFrame(rows)


class Kernel:
    def __init__(self,delta,resolution=600):
        self.delta=np.sort(np.asarray(delta,float))
        self.loss=np.maximum(-self.delta,0.).mean()
        self.gain=np.maximum(self.delta,0.).mean()
        cross=np.sqrt(self.gain*self.loss)
        self.d=self.loss+cross
        self.r=self.gain+cross
        # Boundaries at jumps of the empirical tail keep all integration cells
        # inside a single constant segment of that function.
        jumps=LOW-self.delta
        self.edges=np.unique(np.r_[np.linspace(LOW,HIGH,resolution+1),
                                   jumps[(jumps>LOW)&(jumps<HIGH)]])
        self.mid=(self.edges[:-1]+self.edges[1:])/2

    def cdf(self,z):
        z=np.asarray(z)
        if self.r+self.d==0:
            return (z>=0).astype(float)
        negative=z<0
        result=np.empty(z.shape)
        result[negative]=(self.d/(self.d+self.r)*np.exp(z[negative]/self.d)
                          if self.d else 0.)
        result[~negative]=(1-self.r/(self.d+self.r)*np.exp(-z[~negative]/self.r)
                           if self.r else 1.)
        return result

    def tails(self,x):
        return (self.cdf(LOW-x),
                np.searchsorted(self.delta,LOW-x,side='right')/len(self.delta))

    def interior(self,x):
        return np.diff(self.cdf(self.edges[None,:]-x[:,None]),axis=1)

    def forecast(self,x):
        x=np.asarray(x,float)
        old,emp=self.tails(x)
        qo,qe=self.tails(self.mid)
        # Three years from x require the two-year risks at all interior cells.
        bins=self.interior(self.mid)
        second=qe+(1-qe)/(1-qo)*(bins@qe)
        third=emp+(1-emp)/(1-old)*(self.interior(x)@second)
        baseline=np.array([risk(v,self.loss,self.gain) for v in x])
        assert np.all((third>=0)&(third<=1+1e-12))
        return old,emp,baseline,third


def predict(train,test,drop='',resolution=600):
    tr=train[train.site.ne(drop)]
    changes=collect(tr)
    tr_outcome=tr[['y1','y2','y3']].apply(lambda s:first_exit(s),axis=1)
    overall=tr_outcome.mean()
    band=tr_outcome.groupby(tr.x.ge(.7)).mean()
    parts=[]
    for (env,older),g in test.groupby(['env',test.age.ge(60)]):
        cell=changes[changes.env.eq(env)&changes.older.eq(older)]
        if cell.empty:
            cell=changes[changes.env.eq(env)]
        if cell.empty:
            continue
        kernel=Kernel(cell.delta,resolution)
        q_old,q_emp,baseline,emp=kernel.forecast(g.x.to_numpy())
        part=g[['id','part','site','env','age','year','x']].copy()
        part['drop_train_site']=drop or 'none'
        part['reserve']=part.x-LOW
        part['steps']=len(cell)
        part['old1']=q_old
        part['tail1']=q_emp
        part['old3']=baseline
        part['tail3']=emp
        part['reserve3']=g.x.ge(.7).map(band).fillna(overall)
        part['frequency3']=overall
        parts.append(part)
    return pd.concat(parts,ignore_index=True)


def main(cache,out):
    out.mkdir(exist_ok=True,parents=True)
    train=pd.read_csv(cache/'train.csv')
    test=pd.read_csv(cache/'predictors.csv')
    assert train.part.eq('train').all() and set(train.id).isdisjoint(test.id)
    assert not {'y1','y2','y3'}.intersection(test)
    changes=collect(train)
    support=[]
    for (env,older),g in changes.groupby(['env','older']):
        for reserve in (.05,.10,.20,.30,.39):
            support.append(dict(env=env,age60plus=older,steps=len(g),trees=g.tree.nunique(),
                sites=g.site.nunique(),declines=int(g.delta.lt(0).sum()),reserve=reserve,
                exhausts=int(g.delta.le(-reserve).sum()),actual_exits=int(g.crossed.sum())))
    pd.DataFrame(support).to_csv(out/'support.csv',index=False)
    pieces=[predict(train,test,drop=drop) for drop in ['',*sorted(train.site.unique())]]
    p=pd.concat(pieces,ignore_index=True)
    p.to_csv(out/'predictions.csv',index=False)
    frozen={'training_trees':len(train),'annual_steps':len(changes),'test_trees':len(test),
            'sha256':hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest()}
    (out/'freeze.json').write_text(json.dumps(frozen,indent=2),encoding='utf-8')
    print(frozen)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('cache',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    main(args.cache,args.out)
