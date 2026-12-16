"""Paired timing diagnostics and retrospective transfer. Use a local file or fetch the pinned archive."""
import sys,hashlib,io,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent
url='https://raw.githubusercontent.com/nstroustrup/2022_hierarchical_process_model/ce9208276dc2fdaad860911da74a393b44d459ad/data/all_spans.csv.gz'
data=Path(sys.argv[1]).read_bytes() if len(sys.argv)>1 else urllib.request.urlopen(url,timeout=90).read()
assert hashlib.sha256(data).hexdigest()=='628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f'
x=pd.read_csv(io.BytesIO(data),compression='gzip').query('control==1')
assert len(x)==8535 and x.Censored.eq(0).all() and x.status.eq(1).all()
def cdf(values,t):
    return np.searchsorted(np.sort(values),t,side='right')/len(values)
grid=np.arange(0,40.01,.5)
rows=[]
for marker in ['slow_age','movement_cessation']:
    for strict in [False,True]:
        v=x[x[marker].gt(0)&x.expansion.ge(x[marker])] if strict else x
        for group,h in v.groupby('Experiment'):
            train=v[v.Experiment!=group]
            a=h[marker].to_numpy()
            t=h.expansion.to_numpy()
            lag=t-a
            measured=cdf(t,grid)
            other_lags=(train.expansion-train[marker]).to_numpy()
            transfer=cdf(other_lags,grid[:,None]-a).mean(1)
            rows.append(dict(marker=marker,strict=strict,experiment=group,n=len(a),zero_age=sum(a==0),
                negative=sum(lag<0),same=sum(lag==0),above_day=sum(lag>1),mean_age=a.mean(),
                mean_death=t.mean(),mean_lag=lag.mean(),median_lag=np.median(lag),
                mae_instant=np.abs(cdf(a,grid)-measured).mean(),
                mae_delay=np.abs(transfer-measured).mean(),
                mae_other=np.abs(cdf(train.expansion,grid)-measured).mean()))
        diff=v.expansion-v[marker]
        print(marker,strict,len(v),diff.median(),(diff>1).mean())
out=pd.DataFrame(rows)
out.to_csv(D/'delays.csv',index=False)
print(out.groupby(['marker','strict']).agg({'n':['size','sum'],'zero_age':'sum','negative':'sum','same':'sum','mean_lag':['min','max'],'mae_instant':'mean','mae_delay':'mean','mae_other':'mean'}).to_string())

