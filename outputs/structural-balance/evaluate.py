"""First freeze predictions from structure.csv.gz, then score validation.csv.gz."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import beta

OUT = Path(__file__).resolve().parent
KEY = ['species','group']
SETS = ['A','B','both','either']
MIN_N = 10

def cp(k,n,tail,lower):
    if lower:
        return 0. if k==0 else beta.ppf(tail,k,n-k+1)
    return 1. if k==n else beta.isf(tail,k+1,n-k)

def difference(g,lo,hi,m):
    young,old = [g[g.old.eq(i)] for i in [0,1]]
    ny,no = len(young),len(old)
    yl,yh = (young[c].sum() for c in [lo,hi])
    ol,oh = (old[c].sum() for c in [lo,hi])
    tail = .05/(4*m)
    return (ol/no-yh/ny,oh/no-yl/ny,
            cp(ol,no,tail,True)-cp(yh,ny,tail,False),
            cp(oh,no,tail,False)-cp(yl,ny,tail,True))

def direction(low,high):
    eps = 1.e-12
    if np.min(low)>=-eps and np.max(high)<=eps:
        return 'equal'
    if np.min(low)>=-eps:
        return 'nondecreasing'
    if np.max(high)<=eps:
        return 'nonincreasing'
    return 'undetermined'

def predict():
    d = pd.read_csv(OUT/'structure.csv.gz')
    d['both'] = d.A & d.B
    d['either'] = d.A | d.B
    rows = []
    for (sp,gr),g in d.groupby(KEY):
        counts = g.old.value_counts()
        r = {'species':sp,'group':gr,'D_young':counts.get(0,0),'D_old':counts.get(1,0)}
        if min(r['D_young'],r['D_old'])>=MIN_N:
            ds = [difference(g,c,c,4) for c in SETS]
            for c,x in zip(SETS,ds):
                r['delta_'+c],_,r['L_'+c],r['U_'+c] = x
            r['direction'] = direction([x[0] for x in ds],[x[1] for x in ds])
            r['direction_95'] = direction([x[2] for x in ds],[x[3] for x in ds])
            r['min_delta_q'] = min(0,*[x[0] for x in ds])
            r['max_delta_q'] = max(0,*[x[1] for x in ds])
            if ds[0][0]*ds[1][0]<0:
                # q=q0+u*A+v*B only; zero net at v/u=ratio.
                r['v_over_u_at_zero'] = -ds[0][0]/ds[1][0]
        rows.append(r)
    pd.DataFrame(rows).to_csv(OUT/'predictions.csv',index=False)

def check():
    d = pd.read_csv(OUT/'validation.csv.gz')
    p = pd.read_csv(OUT/'predictions.csv')
    rows = []
    for (sp,gr),g in d.groupby(KEY):
        counts = g.old.value_counts()
        r = {'species':sp,'group':gr,'V_young':counts.get(0,0),'V_old':counts.get(1,0)}
        if min(r['V_young'],r['V_old'])>=MIN_N:
            for c in ['total','focal','rest']:
                lo,hi = c+'_lo',c+'_hi'
                for a,label in enumerate(['young','old']):
                    b = g[g.old.eq(a)]
                    r[c+'_'+label+'_certain'] = b[lo].sum()
                    r[c+'_'+label+'_possible'] = b[hi].sum()
                for col,x in zip(['min','max','L95','U95'],difference(g,lo,hi,3)):
                    r[c+'_'+col] = x
        rows.append(r)
    v = p.merge(pd.DataFrame(rows),on=KEY,how='outer',validate='1:1')
    v['eligible'] = v[['D_young','D_old','V_young','V_old']].fillna(0).min(axis=1).ge(MIN_N)
    v.to_csv(OUT/'results.csv',index=False)
    s = v[v.eligible]
    print(s.groupby(['species','direction']).size().to_string())
    print(s[['species','group','direction','delta_A','delta_B','total_min','total_max','total_L95','total_U95']].round(3).to_string(index=False))

if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['predict','check'])
    if parser.parse_args().stage=='predict':
        predict()
    else:
        check()
