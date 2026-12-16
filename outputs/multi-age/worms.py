"""Use wild-type individual trajectories only, keeping one entire animal in one arm."""
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import load_workbook

file,out=map(Path,sys.argv[1:3])
sheet=load_workbook(file,read_only=True,data_only=True).active
rows=list(sheet.values)
d=pd.DataFrame([r[:9] for r in rows[1:] if r[1]=='Control'],columns=rows[0][:9])
organs=['Pharynx','Gonad','Tumor']
ages=[1,4,7,11,14]
events=[]
summary=[]
validation=[]
for cut in [3,4,5]:
    individuals=[]
    agecounts={}
    for animal,g in d.groupby('Worm'):
        t=g.ObvLifespan.unique()
        if len(t)!=1:
            if cut==4:
                print('Conflicting recorded death ages, excluded:',animal,sorted(t))
            continue
        death=int(t[0])
        held=hashlib.sha256(str(animal).encode()).digest()[0]%2
        row={'animal':animal,'death':death,'held':held}
        for organ in organs:
            sub=g[(g.Day<death)&g[organ].notna()].sort_values('Day')
            signature=[]
            first=None
            previous=None
            for obs in sub.itertuples():
                day=int(obs.Day)
                score=getattr(obs,organ)
                if previous is not None and not signature:
                    c=agecounts.setdefault((organ,day),[0,0])
                    c[0]+=1
                    if score>=cut:
                        c[1]+=1
                        first=day
                        events.append(dict(animal=animal,organ=organ,cut=cut,last_below=previous,registered=day,
                                           death=death,registered_delay=death-day,held=held))
                if score>=cut:
                    signature.append(day)
                previous=day
            row[organ]=first
        individuals.append(row)
    a=pd.DataFrame(individuals)
    tr=a[a.held.eq(0)]
    te=a[a.held.eq(1)]
    for (organ,day),(n,k) in agecounts.items():
        summary.append(dict(cut=cut,organ=organ,visit_day=day,assessed_at_risk=n,new=k))
    for model,signals in [('pharynx',organs[:1]),('three',organs)]:
        # Allocate each worm once to the first detected event, retaining ties as a joint state.
        state={}
        for r in tr.itertuples():
            obs={s:getattr(r,s) for s in signals if pd.notna(getattr(r,s))}
            if obs:
                u=int(min(obs.values()))
                label='+'.join(s for s in signals if obs.get(s)==u)
                state.setdefault(label,[]).append((u,int(r.death-u)))
        # Within each state, transfer the empirical waiting-time distribution separately.
        mass=np.zeros(80)
        paired=np.zeros(80)
        for data in state.values():
            days,lags=np.array(data).T
            start=np.bincount(days,minlength=40)/len(tr)
            delay=np.bincount(lags,minlength=40)/len(lags)
            mass[:79]+=np.convolve(start,delay)
            paired+=np.bincount(days+lags,minlength=80)/len(tr)
        for lo,hi in [(8,12),(13,17),(18,22)]:
            def risk(m):
                den=1-m[:lo].sum()
                return m[lo:hi+1].sum()/den if den>1e-10 else np.nan
            known=te.death.ge(lo)
            deaths=te.death.between(lo,hi).sum()
            reference=np.bincount(tr.death,minlength=80)/len(tr)
            validation.append(dict(cut=cut,model=model,day0=lo,day1=hi,train=len(tr),test=len(te),
                             available=len(te[known]),dead=deaths,observed=deaths/known.sum(),
                             predicted=risk(mass),paired=risk(paired),reference=risk(reference),
                             donor_coverage=sum(map(len,state.values()))/len(tr)))
    if cut==4:
        a.to_csv(out/'worm_individuals.csv',index=False)
        print('cohort',len(a),len(tr),len(te),a[organs].notna().sum().to_dict(),a[organs].min(axis=1).notna().sum())
e=pd.DataFrame(events)
e.to_csv(out/'worm_events.csv',index=False)
pd.DataFrame(summary).to_csv(out/'worm_age_rates.csv',index=False)
v=pd.DataFrame(validation)
v.to_csv(out/'worm_validation.csv',index=False)
print(v[v.cut.eq(4)].round(3).to_string(index=False))
print(e[e.cut.eq(4)].groupby('organ').registered_delay.agg(['count','median','min','max']).to_string())
rng=np.random.default_rng(42)
tested=pd.read_csv(out/'worm_individuals.csv').query('held==1').death.to_numpy()
sample=rng.choice(tested,size=(5000,len(tested)),replace=True)
observed=[]
for lo in [8,13,18]:
    at_risk=(sample>=lo).sum(axis=1)
    observed.append(((sample>=lo)&(sample<lo+5)).sum(axis=1)/np.where(at_risk>0,at_risk,np.nan))
diffs=[b-a for a,b in zip(observed,observed[1:])]
pd.DataFrame([{'transition':s,'lo95':np.nanquantile(v,.025),'hi95':np.nanquantile(v,.975)}
              for s,v in zip(['8_to_13','13_to_18'],diffs)]).to_csv(out/'worm_contrast_uncertainty.csv',index=False)
