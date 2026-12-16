"""Two independent finite-size checks. No fitting."""
import math,csv
import numpy as np
from pathlib import Path
out=Path(__file__).parent
rows=[]
# Gavrilov-type conditional binomial blocks. p=1/2, M=2^n, r=b/n, b=1.
for n in [10,30,100,300,1000,3000]:
    t=np.linspace(0,2,201)
    a=1-np.exp(-t/n)/2
    v=np.exp(n*np.log(2*a))
    tiny=2.**(-n) if n<1023 else 0.
    H=(np.log1p(-tiny)-np.log1p(-tiny*v))/tiny if tiny else v-1
    mu=v*np.exp(-t/n)/(2*a)/(1-tiny*v)
    rows.append(dict(model='binomial',parameter=n,ratio=mu[-1]/np.exp(2),hazard_error=max(abs(mu/np.exp(t)-1)),survival_error=max(abs(np.exp(-H)-np.exp(1-np.exp(t))))))
# Three nodes. Death after two simultaneous post-update defects. Collapse by symmetry.
r=.25;K=6/r-3
for g in [.04,.02,.01,.005,.002,.001]:
    p00=(1-g)**3;p01=3*g*(1-g)**2
    p10=r*(1-g)**2;p11=(1-r)*(1-g)**2+r*2*g*(1-g)
    P=np.array([[p00,p01],[p10,p11]])
    v=np.linalg.eigvals(P).real.max();h=1-v
    t=np.linspace(0,3,121)
    S=np.array([np.linalg.matrix_power(P,int(u/(K*g*g)))[0].sum() for u in t])
    rows.append(dict(model='cascade',parameter=g,ratio=h/(K*g*g),hazard_error=abs(h/(K*g*g)-1),survival_error=max(abs(S-np.exp(-t)))))
assert rows[5]['hazard_error']<.004 and rows[-1]['hazard_error']<.03
with (out/'limits.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for r in rows:print(r['model'],r['parameter'],round(r['ratio'],6),round(r['survival_error'],6))

