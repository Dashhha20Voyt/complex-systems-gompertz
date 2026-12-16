"""Within-study sensitivity with hand-scored event times on matched worms."""
import hashlib
import numpy as np
import pandas as pd
from animals import ROOT, OUT, load, cell_curves, summarize, BOOT

if __name__=='__main__':
    manual=ROOT/'work/terminal-lag/manual.csv.gz'
    assert hashlib.sha256(manual.read_bytes()).hexdigest()=='a649f346de03fa7c892d2c8857396b5a539394adaa12d6a9dccfd5175e55fcd3'
    h=pd.read_csv(manual)
    keys=['Experiment','Plate.Name','Group.ID']
    worm,_,_=load('worm')
    assert not h.duplicated(keys).any() and not worm.duplicated(keys).any()
    m=h.merge(worm[keys+['cell','unit','fold','U','T']],on=keys,validate='1:1')
    assert m[['movement_cessation','expansion']].gt(0).all().all() and m.status.eq(1).all()
    curves=[];windows=[];grid=np.arange(6,35,4)
    for mode in ['manual','automatic_matched','auto_to_manual']:
        all_s=[];counts=np.zeros((2,7),dtype=int);n=[0,0,0]
        rng=np.random.default_rng(1328)
        for cell,g in m.groupby('cell'):
            arms=[g[g.fold==i].copy() for i in range(3)]
            if min(map(len,arms))==0:continue
            for i,arm in enumerate(arms):
                if mode=='manual' or (mode=='auto_to_manual' and i==2):
                    arm['U']=arm.movement_cessation
                    arm['T']=arm.expansion
            n=[a+len(b) for a,b in zip(n,arms)]
            all_s.append(cell_curves(*arms,grid,rng,BOOT))
            y=(arms[2]['T'].to_numpy()[:,None]>grid).sum(axis=0)
            counts+=np.stack([y[:-1],-np.diff(y)])
        summarize(mode,0,'all',np.mean(all_s,axis=0),counts,grid,(curves,windows),True)
    pd.DataFrame(curves).to_csv(OUT/'manual_curves.csv',index=False)
    pd.DataFrame(windows).to_csv(OUT/'manual_classes.csv',index=False)
    pd.DataFrame([dict(match=len(m),cells=len(all_s),nA=n[0],nM=n[1],nV=n[2],
        lag_median=(m.expansion-m.movement_cessation).median(),negative=(m.expansion<m.movement_cessation).sum())]).to_csv(OUT/'manual_counts.csv',index=False)
    print(len(m),len(all_s),n); print(pd.DataFrame(windows)[['method','window','point','interval_class','mae']].to_string(index=False))
