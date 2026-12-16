"""Freeze q and the fixed-cutoff forecast on C, then open outcomes on V."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
RATIO=41/14
Q=['00','10','01','11']  # integer encoding A + 2B
KEY=['split','state','weather']
EPS=1.e-12

def rates(g):
    n=len(g)
    if not n:
        return (np.nan,)*4
    a,b=int(g.lo.sum()),int(g.hi.sum())
    return (a/n,b/n,0. if a==0 else beta.ppf(.005,a,n-a+1),
            1. if b==n else beta.isf(.005,b+1,n-b))

def linear(bounds,weights,ci=False):
    low,high=0.,0.
    for r,w in zip(bounds,weights,strict=True):
        if abs(w)<EPS:
            continue
        a,b=r[2:4] if ci else r[:2]
        low+=w*(a if w>0 else b)
        high+=w*(b if w>0 else a)
    return low,high

def label(ab):
    a,b=ab
    if not np.isfinite([a,b]).all(): return 'missing'
    if a>EPS: return 'older_higher'
    if b< -EPS: return 'younger_higher'
    return 'unresolved'

def store(row,name,pair):
    row[name+'_lo'],row[name+'_hi']=pair

def cells(g):
    return [g[g.cell.eq(i)] for i in range(4)]

def calcs(g):
    bounds=[rates(x) for x in cells(g)]
    return bounds,linear(bounds,[RATIO-1,-RATIO,1,0])

def leave(g,fn):
    groups=g.county.unique()
    if len(groups)<2:
        return np.nan,np.nan,0,len(groups)
    intervals=[fn(g[~g.county.eq(c)]) for c in groups]
    has=[p for p in intervals if np.isfinite(p).all()]
    return (min(x[0] for x in has) if has else np.nan,
            max(x[1] for x in has) if has else np.nan,len(has),len(groups))

def predict(expanded=False):
    tag='-expanded' if expanded else ''
    p=pd.read_csv(OUT/('panel'+tag+'.csv.gz'),dtype={'county':str})
    rows=[]; counts=[]
    for split in (['geo'] if expanded else ['geo','site']):
        for (st,e),g in p.groupby(['state','weather']):
            c=g[g[split].eq('C')]
            r=dict(split=split,state=st,weather=e,N_C=len(c),counties_C=c.county.nunique())
            bounds,k=calcs(c)
            for name,b,sg in zip(Q,bounds,cells(c),strict=True):
                counts.append(dict(split=split,state=st,weather=e,cell=name,n=len(sg),
                                   certain=sg.lo.sum(),possible=sg.hi.sum(),low=b[0],high=b[1],
                                   L95=b[2],U95=b[3]))
                r['n'+name]=len(sg)
                store(r,'q'+name,b[:2])
            for suffix,ci in [('',False),('_95',True)]:
                store(r,'u'+suffix,linear(bounds,[-1,1,0,0],ci))
                store(r,'v'+suffix,linear(bounds,[-1,0,1,0],ci))
                kval=linear(bounds,[RATIO-1,-RATIO,1,0],ci)
                store(r,'K'+suffix,kval)
                store(r,'fixed'+suffix,[x/4 for x in kval])
                r['forecast'+suffix]=label(kval)
            lo,hi,n,m=leave(c,lambda x:calcs(x)[1])
            r.update(leave_C_K_lo=lo,leave_C_K_hi=hi,leave_C_valid=n,leave_C_total=m)
            rows.append(r)
    pd.DataFrame(counts).to_csv(OUT/('calibration-cells'+tag+'.csv'),index=False)
    pd.DataFrame(rows).to_csv(OUT/('forecasts'+tag+'.csv'),index=False)

def deltav(g):
    return linear([rates(g[g.old.eq(i)]) for i in [0,1]],[-1,1])

def check(expanded=False):
    tag='-expanded' if expanded else ''
    p=pd.read_csv(OUT/('panel'+tag+'.csv.gz'),dtype={'county':str})
    f=pd.read_csv(OUT/('forecasts'+tag+'.csv'))
    rows=[]
    for row in f.itertuples():
        g=p[p.state.eq(row.state)&p.weather.eq(row.weather)&p[row.split].eq('V')]
        groups=[g[g.old.eq(i)] for i in [0,1]]
        r=dict(split=row.split,state=row.state,weather=row.weather,N_V=len(g),counties_V=g.county.nunique())
        bounds=[rates(x) for x in groups]
        for s,b,sg in zip(['young','old'],bounds,groups,strict=True):
            r['n_'+s]=len(sg)
            r[s+'_certain'],r[s+'_possible']=sg.lo.sum(),sg.hi.sum()
            store(r,'risk_'+s,b[:2])
        delta=linear(bounds,[-1,1])
        store(r,'observed',delta)
        store(r,'observed_95',linear(bounds,[-1,1],True))
        r['observed_sign']=label(delta)
        r['observed_sign_95']=label((r['observed_95_lo'],r['observed_95_hi']))
        lo,hi,n,m=leave(g,deltav)
        r.update(leave_V_delta_lo=lo,leave_V_delta_hi=hi,leave_V_valid=n,leave_V_total=m)
        if min(map(len,groups))>0:
            probs=[np.bincount(s.cell,minlength=4)/len(s) for s in groups]
            weights=probs[1]-probs[0]
            for j,name in enumerate(Q):
                r['delta_p'+name]=weights[j]
            for name,w in [('A',[0,1,0,1]),('B',[0,0,1,1]),('both',[0,0,0,1])]:
                r['delta_'+name]=float(weights@w)
            qb=[(getattr(row,'q'+name+'_lo'),getattr(row,'q'+name+'_hi')) for name in Q]
            store(r,'local_composition',linear(qb,weights))
        r['eligible']=min(row.n00,row.n10,row.n01,*(len(s) for s in groups))>=10
        rows.append(r)
    res=f.merge(pd.DataFrame(rows),on=KEY,validate='1:1')
    res.to_csv(OUT/('results'+tag+'.csv'),index=False)
    keep=res[res.eligible]
    print(keep.groupby(['split','forecast','observed_sign']).size().to_string())
    print(keep[keep.split.eq('geo')][['state','weather','n00','n10','n01','n_young','n_old','u_lo','u_hi','v_lo','v_hi','fixed_lo','fixed_hi','observed_lo','observed_hi']].round(4).to_string(index=False))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['predict','check'])
    parser.add_argument('--expanded',action='store_true')
    args=parser.parse_args()
    if args.stage=='predict':
        predict(args.expanded)
    else:
        check(args.expanded)
