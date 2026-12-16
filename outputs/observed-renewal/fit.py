"""Estimate the transition models without reading death records."""
import os
for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from network import Panel,validate,transition_score,names,spectral
from prepare import OUT

def main(folder):
    validate()
    g=pd.read_csv(folder/'pairs23.csv')
    rows=[]
    for sp,data in g.groupby('species'):
        train=data[data.train]
        test=data[~data.train].copy()
        panel=Panel(train)
        independent,loss0,ok=panel.fit(False)
        theta,loss,ok2=panel.fit()
        alternative,loss2,ok3=panel.fit(initial=np.r_[independent,np.full(6,.001/panel.scale)])
        if loss2<loss:theta,loss,ok2=alternative,loss2,ok3
        assert loss<loss0+1e-6
        wider,wide_loss,ok4=panel.fit(upper=30,initial=theta)
        test['full']=transition_score(theta,test)
        test['ind']=transition_score(independent,test)
        rec=dict(species=sp,clusters=len(panel.clusters),train=len(train),test=len(test),
                 median_gap=panel.scale,fit=loss,fit_ind=loss0,held=test.full.mean(),
                 held_ind=test.ind.mean(),gain=(test.ind-test.full).mean(),converged=ok and ok2,
                 near_limit=bool(max(theta)*panel.scale>14.99),
                 wider_shift=max(abs(wider-theta))*panel.scale,wide_loss=wide_loss,
                 lambda_if_s_zero=spectral(theta),all_bad_end=int(test.end.eq(7).sum()))
        rec.update(zip(names,theta))
        rec.update(zip(['ind_'+s for s in names[:6]],independent))
        rows.append(rec)
        test.to_csv(folder/('trans23_'+sp+'.csv'),index=False)
    r=pd.DataFrame(rows)
    r.to_csv(OUT/'rates.csv',index=False)
    print(r[['species','clusters','gain','converged','near_limit','wider_shift']].round(5).to_string(index=False))
if __name__=='__main__':main(Path(sys.argv[1]))

