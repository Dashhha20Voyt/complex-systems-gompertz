"""Numerical cross-check using an independently constructed continuous-time population process."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.linalg import expm

root=Path(__file__).resolve().parent
digest=hashlib.sha256((root/"frozen.csv").read_bytes()).hexdigest()
assert digest=="f455dcd6d92059b01a531762217f166ab3b8415a8d65a62d6204ba8ee64a5b87"
fits=pd.read_csv(root/"fits.csv",dtype={"omit":str}).query("omit=='none'")
for f in fits.itertuples():
    a,b=f.a,f.b
    scale=np.log1p((b-a)/(1-b))/(b-a)
    rate_up,rate_down=b*scale,a*scale
    gen=np.zeros((81,81))
    for n in range(1,81):
        gen[n,n-1]=n*rate_down
        if n<80:
            gen[n,n+1]=n*rate_up
        gen[n,n]=-gen[n].sum()
    kernel=expm(gen)
    assert np.allclose(kernel[:7,0], a**np.arange(7),atol=1e-10)
    two=a+(1-a)*(1-b)*a/(1-b*a)
    assert np.allclose((kernel@kernel)[:7,0],two**np.arange(7),atol=1e-9)
s=pd.read_csv(root/"calendar.csv")
assert len(s)==8 and s.n.sum()==307 and s.incomplete.sum()==0
assert (s.observed_change>0).all()
d=pd.read_csv(root/"observed.csv")
assert (d.deaths/d.at_risk-d.observed).abs().max()<1e-10 and not d.missing.any()
print("Verified frozen predictions, matrix-exponential check, sizes, risks and signs.")
