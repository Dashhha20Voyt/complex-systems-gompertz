"""Re-check the landmark among individuals known to be alive. Run from any directory."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

out=Path(__file__).resolve().parent
source=out.parent/'replacement-history'/'two_visits.csv'
allrows=pd.read_csv(source,dtype={'Code':str})
vis=allrows.dropna(subset=['sprout','late'])
p=vis.loc[vis.late.eq(1)].copy()
assert p.Code.is_unique and p.sprout.isin([0,1]).all()
assert p.day.between(27,30).all() and p.day2.between(48,51).all()
known=p.live_root.notna() & p.live_stem.notna()
assert np.array_equal(((p.live_root.eq(0)&p.live_stem.eq(0))[known]).astype(int),p.dead_exam[known])
dates=p.loc[known,'dig_date'].str.replace(r'^(\d{1,2}-[a-zA-Z]{3})$',r'\1-24',regex=True)
assert (pd.to_datetime(dates,format='%d-%b-%y')>pd.to_datetime(p.loc[known,'late_date'])).all()
def vals(x):
    n=len(x);k=int(x.dead_exam.count());d=int(x.dead_exam.sum())
    return dict(n=n,assessed=k,dead=d,unknown=n-k,low=d/n,high=(d+n-k)/n,early=x.sprout.sum(),p_early=x.sprout.mean(),age_min=x.age_days.min(),age_max=x.age_days.max())
for name,cols in [('speed',['sprout']),('age',['Cohort']),('speed_env',['dry','clip','sprout']),('age_env',['dry','clip','Cohort'])]:
    tbl=pd.DataFrame([{**dict(zip(cols,key)),**vals(g)} for key,g in p.groupby(cols)])
    print(name,tbl.to_string(index=False))
    tbl.to_csv(out/(name+'.csv'),index=False)
early=vals(p[p.sprout==1]);late=vals(p[p.sprout==0])
print('retained',len(allrows),len(vis),len(p))
print('bounds late minus early', late['low']-early['high'],late['high']-early['low'])
print('Fisher descriptive',fisher_exact([[late['dead'],late['assessed']-late['dead']],[early['dead'],early['assessed']-early['dead']]]))
pair=p[p.Cohort.isin([1,3])].copy()
def classify(a,b):
    if a['low']>b['high']:return 1
    if a['high']<b['low']:return -1
    if a['low']==a['high']==b['high']==b['low']:return 0
    return None
def forecast(exact):
    rows=[];cols=['dry','clip']+(['Species'] if exact else [])
    for (block,*cell),t in pair.groupby(['Block']+cols):
        train=pair[pair.Block.ne(block)].copy()
        for col,val in zip(cols,cell):train=train[train[col].eq(val)]
        row=dict(block=block,**dict(zip(cols,cell)),n_test=len(t))
        groups=[x.loc[x.Cohort.eq(a)] for x in [train,t] for a in [1,3]]
        row.update(dict(zip(['n_train_old','n_train_young','n_test_old','n_test_young'],map(len,groups))))
        if all(map(len,groups)):
            ao,ay,bo,by=map(vals,groups)
            pred=int(np.sign(ay['p_early']-ao['p_early']))
            actual=classify(bo,by)
            row.update(pred=pred,actual=actual,
                lo=bo['low']-by['high'],hi=bo['high']-by['low'],
                status='equal-marker' if not pred else 'uncertain' if actual is None else 'equal-risk' if actual==0 else 'match' if pred==actual else 'opposite')
        else:row.update(status='missing-age-group')
        rows.append(row)
    tab=pd.DataFrame(rows)
    print('heldout exact species',exact,tab.status.value_counts().to_dict(),tab.groupby('status').n_test.sum().to_dict())
    tab.to_csv(out/('heldout_same_species.csv' if exact else 'heldout_environment.csv'),index=False)
forecast(False);forecast(True)
match=[]
for key,g in pair.groupby(['Block','Subplot','Species','dry','clip']):
    if g.Cohort.nunique()!=2:continue
    o,y=[vals(g[g.Cohort.eq(a)]) for a in (1,3)]
    match.append(dict(block=key[0],subplot=key[1],species=key[2],dry=key[3],clip=key[4],n=len(g),early_old=o['p_early'],early_young=y['p_early'],riskdiff_lo=o['low']-y['high'],riskdiff_hi=o['high']-y['low']))
print('overlap same fire/species/treatment',len(match),sum(x['n'] for x in match))
pd.DataFrame(match,columns=['block','subplot','species','dry','clip','n','early_old','early_young','riskdiff_lo','riskdiff_hi']).to_csv(out/'same_fire_species.csv',index=False)
# Additional audit, after the primary comparisons: does the marker rank risk at fixed cohort/environment?
# A discordant pair needs an observed death, an observed survivor and different marker values.
audit=[]
for cols in [['Cohort','dry','clip'],['Cohort','dry','clip','Species'],['Cohort','dry','clip','Species','burn_unit']]:
    good=bad=0; focal=set()
    for _,g in p.dropna(subset=['dead_exam']).groupby(cols):
        for (_,a),(_,b) in itertools.combinations(g.iterrows(),2):
            if a.sprout==b.sprout or a.dead_exam==b.dead_exam:continue
            correct=(a.sprout-b.sprout)*(a.dead_exam-b.dead_exam)<0
            good+=int(correct);bad+=int(not correct)
            focal.add(a.Code if a.dead_exam else b.Code)
    audit.append(dict(strata='+'.join(cols),aligned=good,opposite=bad,distinct_deaths=len(focal)))
print(audit)
pd.DataFrame(audit).to_csv(out/'within_age.csv',index=False)
