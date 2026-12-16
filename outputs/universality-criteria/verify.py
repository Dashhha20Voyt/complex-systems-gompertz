"""Independent checks for the slope bounds, using the convex power test."""
import json
import numpy as np
import pandas as pd
from test_modes import D
x=pd.read_csv(D/'projections.csv.gz').merge(pd.read_csv(D/'modes.csv'),on=['db','id'])
assert len(x)==1980 and x.masked.sum()==61

def max_gap(a,b,p):
    # Max of y - x^p on convex hull of (a,b). For p>=1 check chords.
    best=(b-a**p).max()
    for i in range(len(a)):
        for j in range(i):
            if a[i]==a[j]:
                continue
            slope=(b[i]-b[j])/(a[i]-a[j])
            if min(p*a[i]**(p-1),p*a[j]**(p-1))<slope<max(p*a[i]**(p-1),p*a[j]**(p-1)):
                u=np.exp((np.log(slope)-np.log(p))/(p-1))
                best=max(best,b[i]+slope*(u-a[i])-u**p)
    return best

for row in x.itertuples():
    S=np.asarray(json.loads(row.survival))
    up=down=True
    for i in range(5):
        a,b=S[i+1]/S[i],S[i+2]/S[i]
        up=up and max_gap(a,b,2)<=1e-11
        down=down and (a*a-b).max()<=1e-11
        if np.isfinite(row.lo):
            assert max_gap(a,b,1+np.exp(row.lo))<=2e-10
            assert np.min(b-a**(1+np.exp(row.hi)))>=-2e-10
    assert row.pattern==('flat' if up and down else 'up' if up else 'down' if down else 'other')

# The continuous all-compositions criterion equals the minimum over two-state mixtures.
rng=np.random.default_rng(952)
for n in range(1,11):
    for k in range(200):
        d=rng.random(n)
        a=rng.uniform(-.01,.22,n)
        actual=a.min()
        for i in range(n):
            for j in range(i):
                gap=(d[i]-d[j])**2
                t=np.clip((gap+a[j]-a[i])/(2*gap),0,1)
                actual=min(actual,t*a[i]+(1-t)*a[j]-t*(1-t)*gap)
        radius=np.sqrt(np.clip(a,0,None))
        criterion=a.min()>=0 and (d-radius).max()<=(d+radius).min()
        assert bool(criterion)==bool(actual>=0)
print('Verified all archived annual bounds, 61 reversals and 2000 continuous examples.')

