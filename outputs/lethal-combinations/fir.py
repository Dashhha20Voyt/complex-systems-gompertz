"""Exploratory retest of the 8/8 subalpine fir finding on additional FIA sites."""
import numpy as np
import pandas as pd
from panels import prior, OUT
from analyze import support,averages,shape
from evaluate import get_risks

if __name__=='__main__':
    panels=[]
    for st in ['CO','UT','WY']:
        g=prior.forest(st)
        g=g[g.species.eq('Abies lasiocarpa')].copy()
        g['env']+='/shade'+((g.z.astype(int)//2)%2).astype(str)
        g['z']=g.z.astype(int)%2+2*(g.z.astype(int)//4)
        panels.append(g)
    all_firs=prior.finish(pd.concat(panels,ignore_index=True),2)
    all_firs['cell']=all_firs.env
    w,n=support(all_firs,4)
    rows=[];summary=[]
    for label,valid in [('all',all_firs),('standardized',all_firs[all_firs.env.isin(w.index)])]:
        for arm,g in valid.groupby('a'):
            h=g[g.z.eq(3)]
            summary.append(dict(sample=label,split='A' if arm else 'B',n=len(g),both=len(h),
                deaths=h.y.eq(1).sum(),survivors=h.y.eq(0).sum(),missing=h.y.isna().sum(),
                plots=h.unit.nunique(),survivor_plots=h[h.y.eq(0)].unit.nunique()))
    a=all_firs[all_firs.a & all_firs.cell.isin(w.index)].copy()
    b=all_firs[~all_firs.a & all_firs.cell.isin(w.index)]
    a['joint']=a.z.eq(3)
    a['first']=a.z.astype(int)%2
    a['second']=a.z.astype(int)//2
    a['independent']=a.groupby(['cell','band'])[['first','second']].transform('mean').prod(axis=1)
    values=averages(a,w,['joint','independent'],4)
    obs,_=get_risks(b,w,4,9317)
    for j in range(4):
        rows.append(dict(band=j+1,source_state='CO+UT+WY',joint=values[j,0],
           independent=values[j,1],risk=obs['risk'+str(j+1)],joint_class=shape(values[:,0]),
           independent_class=shape(values[:,1]),observed_class=obs['obs'],confirmed=obs['confirmed'],
           min_per_band=n,cells=len(w)))
    pd.DataFrame(summary).to_csv(OUT/'fir_validation.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'fir_ages.csv',index=False)
    print(pd.DataFrame(summary).to_string(index=False))
