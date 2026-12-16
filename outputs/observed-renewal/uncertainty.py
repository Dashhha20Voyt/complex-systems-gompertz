"""Cluster resampling of panel estimates, conditional on the study design."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from network import Panel,names,spectral
from prepare import OUT

def main(folder,n):
    rng=np.random.default_rng(20261210)
    pairs=pd.read_csv(folder/'pairs23.csv')
    rates=pd.read_csv(OUT/'rates.csv').set_index('species')
    rows=[]
    for sp,t in pairs[pairs.train].groupby('species'):
        panel=Panel(t)
        start=rates.loc[sp,names].to_numpy(float)
        size=len(panel.clusters)
        draws=[]
        failures=0
        for _ in range(n):
            weights=rng.multinomial(size,np.full(size,1/size))
            x,loss,ok=panel.fit(weights=weights,initial=start)
            if ok:draws.append(np.r_[x,spectral(x)])
            else:failures+=1
        for name,values in zip(names+['lambda_if_s_zero'],np.array(draws).T):
            rows.append(dict(species=sp,parameter=name,estimate=rates.at[sp,name],
                lo=np.quantile(values,.025),hi=np.quantile(values,.975),clusters=size,
                repeats=len(draws),failed=failures,positive_fraction=np.mean(values>1e-7)))
        pd.DataFrame(rows).to_csv(OUT/'intervals.csv',index=False)
        print(sp,len(draws),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 200)

