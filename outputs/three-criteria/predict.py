"""Fit no mortality parameters; only A measurements determine predicted classes."""
import json, hashlib, sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
WORK=OUT.parents[1]/'work/three-criteria'
CONTRASTS=[(0,1),(1,2),(2,3),(0,3),(1,3)]
def direction(diff,tol):
    a=np.asarray(diff)
    if not np.isfinite(a).all():return 'unclear'
    if np.all(abs(a)<=tol):return 'flat'
    if np.all(a>=-tol):return 'up'
    if np.all(a<=tol):return 'down'
    return 'mixed'

def classify(tags):
    if len(tags)==1:return {'up':'two_up','down':'two_down','flat':'two_flat'}.get(tags[0],'unclear')
    a,b,c,total,late=tags
    if all(t=='flat' for t in tags):return 'constant'
    if a=='up' and b==c==late=='flat':return 'plateau'
    for sign,label in [('up','rising'),('down','declining')]:
        if total==late==sign and all(t in (sign,'flat') for t in (a,b,c)):
            return label
    return 'unclear'

def project(x,eps):
    contrasts=CONTRASTS if len(x)==4 else [(0,1)]
    return classify([direction(x[j]-x[i],eps) for i,j in contrasts])

def counts(g):
    a=g.a
    tr=g[a].copy()
    m=int(g.m.iloc[0])
    z=tr.z.to_numpy(int)
    tr['good']=np.array([m-int(x).bit_count() for x in z])/m
    good=tr.end.notna()
    p=tr[good].copy()
    start,end=p.z.to_numpy(int),p.end.to_numpy(int)
    p['loss']=[(int(b)&~int(i)).bit_count()/m for i,b in zip(start,end)]
    p['repair']=[(int(i)&~int(b)).bit_count()/m for i,b in zip(start,end)]
    key=['cell','band']
    baseline=tr.groupby(key).good.agg(['mean','size']).rename(columns={'mean':'R','size':'nA'})
    step=p.groupby(key).agg(L=('loss','mean'),G=('repair','mean'),avail=('good','mean'),trans=('good','size'))
    return baseline.join(step).join(g[~a].groupby(key).size().rename('nB')).reset_index()

def main():
    f=pd.read_csv(WORK/'features.csv')
    assert 'y' not in f and f.loc[~f.a,['z','end']].isna().all().all()
    names=['primary','county','tight_time','small']
    predictions=[];profiles=[];weights=[]
    for variant in names:
        for sp,g in f.groupby('species'):
            if variant in ['county','tight_time'] and sp in ['Mus musculus','Caenorhabditis elegans','Plantago lanceolata']:continue
            g=g.copy()
            if variant=='tight_time':g=g[g.dt.between(9.5,10.5)].copy()
            g['cell']=g.strict if variant=='county' else g.env
            nband=2 if sp=='Plantago lanceolata' else 4
            rec=dict(variant=variant,species=sp,groups=nband,screen_A=int(g.a.sum()),screen_B=int((~g.a).sum()),supported=False,
                     full='no_support',reserve='no_support',eps01='no_support',eps05='no_support')
            c=counts(g).fillna(0)
            c['capacity']=c[['trans','nB']].min(axis=1)
            support=c.groupby('cell').agg(n=('band','size'),minimum=('capacity','min'))
            support=support[(support.n==nband)&(support.minimum>=2)]
            c=c.merge(support.minimum.rename('common'),on='cell')
            rec['cells']=len(support)
            if c.empty or c.groupby('band')[['trans','nB']].sum().min().min()<(12 if variant=='small' else 25):
                predictions.append(rec);continue
            w=support.minimum/support.minimum.sum()
            c['w']=c.cell.map(w)
            for col in ['R','L','G','avail']:c[col]*=c.w
            summary=c.groupby('band').sum(numeric_only=True)
            summary['D']=summary.L/summary.avail
            summary['repair']=summary.G/(1-summary.avail)
            if not np.isfinite(summary[['R','D','repair']]).all().all():
                predictions.append(rec);continue
            for cell,val in w.items():weights.append(dict(variant=variant,species=sp,cell=cell,w=val))
            keep=g[g.cell.isin(w.index)]
            for i,r in summary.iterrows():
                age=keep[keep.band.eq(i)&keep.a].age
                profiles.append(dict(variant=variant,species=sp,band=i,age_min=age.min(),age_median=age.median(),age_max=age.max(),
                     R=r.R,D=r.D,G=r.repair,nA=int(r.nA),trans=int(r.trans),nB=int(r.nB)))
            x=summary[['R','D','repair']].to_numpy()*np.array([-1,1,-1])
            rec.update(supported=True,full=project(x,.025),reserve=project(x[:,[0]],.025),eps01=project(x,.01),eps05=project(x,.05))
            u=(1-summary.R)*(1-summary.repair)+summary.R*summary.D
            m=int(g.m.iloc[0])
            for name,prob in [('all_bad',u**m),('any_bad',1-(1-u)**m),('state_only',(1-summary.R)**m)]:
                rec[name]=project(np.log(prob.clip(1e-12,1).to_numpy()[:,None]),np.log(1.25))
            for i,j in (CONTRASTS if nband==4 else [(0,1)]):rec[f'c{i+1}{j+1}']=direction(x[j]-x[i],.025)
            predictions.append(rec)
    for key,obj in [('predictions',predictions),('profiles',profiles),('environment',weights)]:
        pd.DataFrame(obj).to_csv(OUT/(key+'.csv'),index=False)
    hashes={n:hashlib.sha256((OUT/(n+'.csv')).read_bytes()).hexdigest() for n in ('predictions','profiles','environment')}
    (OUT/'freeze.json').write_text(json.dumps(hashes,indent=2),encoding='utf-8')
    print(pd.DataFrame(predictions).query("variant=='primary'")[['species','cells','supported','full','reserve']].to_string(index=False))

if __name__=='__main__':main()
