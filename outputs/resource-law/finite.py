"""Finite-channel check. All time scales and graphs are specified in flow.py."""
import csv
import math
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from flow import ROOT,write_table

def log_moment(N, births, losses, theta):
    x=theta/N
    return N*(births*(math.expm1(x)-x)+losses*(math.expm1(-x)+x))

def crossing(N,births,losses,gap,direction):
    # Optimize the exponential martingale bound over theta >= 0.
    def derivative(theta):
        x=direction*theta/N
        return direction*(births*math.expm1(x)-losses*math.expm1(-x))-gap
    theta=brentq(derivative,0,10*N)
    exponent=log_moment(N,births,losses,direction*theta)-theta*gap
    return math.exp(max(-700.,exponent))

def certificate(N):
    # Graph 00 on [0,4.5]. Cumulative repair 10 and 8.5, loss 9 and 13.5.
    zero=crossing(N,10,9,1,-1)+crossing(N,8.5,13.5,1,-1)
    first=math.exp(log_moment(N,18.5,22.5,-1))
    second=math.exp(log_moment(N,18.5,22.5,-2))
    variance_bound=second-1+zero
    H=40*(math.exp(-7)+.5*(math.exp(-3)-math.exp(-8)))
    Smin=math.exp(-first*H)
    low=1-math.sqrt(second*zero)-variance_bound*H/Smin
    high=first+variance_bound*H/Smin
    cap=crossing(N,18.5,22.5,3,1)
    return dict(N=N,zero=zero,upperExit=cap,first=first,second=second,
                varianceBound=variance_bound,Smin=Smin,lowerRatio=low,upperRatio=high)

def projected(N):
    # The sum follows a birth-death chain until a local group empties.
    # Reflect at 0 and 11 and add an absorbing state via the missing column mass.
    grid=np.arange(11*N+1)
    k=40*np.exp(-grid/N)
    state=np.zeros(len(grid));state[7*N]=1.
    out=[]
    for start,end,rate in [(0,1,6),(1,2,5),(2,4.5,3)]:
        up=N*rate*np.ones(len(grid));up[-1]=0
        down=N*5*np.ones(len(grid));down[0]=0
        Q=diags([up[:-1],-(up+down+k),down[1:]],[-1,0,1],format='csr')
        assert np.max(np.abs(np.asarray(Q.sum(0)).ravel()+k))<1e-10
        # Times separated by 0.1. The endpoint becomes the next initial law.
        steps=round((end-start)*10)
        values=expm_multiply(Q,state,start=0,stop=end-start,num=steps+1)
        for j,v in enumerate(values):
            if start and j==0:continue
            assert v.min()>=-1e-12
            out.append(dict(N=N,t=start+j/10,S=v.sum(),h=v@k/v.sum()))
        state=values[-1].copy()
    return out

def main():
    with (ROOT/'curves.csv').open() as f:
        fluid={float(r['t']):r for r in csv.DictReader(f) if r['graph']=='00'}
    bounds=[certificate(n) for n in [64,128,256,512,1024,2048,4096,8192]]
    write_table('bounds.csv',bounds)
    rows=[]
    for n in [64,128,256,512,1024]:
        cert=certificate(n)
        p=cert['zero']+cert['upperExit']
        for r in projected(n):
            s,h=r['S'],r['h']
            base=float(fluid[r['t']]['hazard'])
            error=40*p/(s-p) if s>p else math.inf
            # For each of W and kW/40, coupled expectations differ by at most p.
            # The sharper conditional ratio bound follows by shared mass, see report.
            r.update(hFluid=base,ratio=h/base,coupling=p,absError=error)
            assert h+error>=base*cert['lowerRatio'] and h-error<=base*cert['upperRatio']
            rows.append(r)
        print(rows[-1],flush=True)
    write_table('finite.csv',rows)
    print(certificate(4096))
if __name__=='__main__':main()

