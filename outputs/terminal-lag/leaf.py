"""Exploratory: complete absence of leaves at a living census and the next census."""
import numpy as np
import pandas as pd
from animals import ROOT, OUT

if __name__=='__main__':
    g=pd.read_csv(ROOT/'work/data32/plant.csv')
    g=g[~g.Individual.eq(90)].copy()
    nxt=g[['Individual','Month','Mortality']].rename(columns={'Mortality':'next'})
    nxt['Month']-=1
    visits=g[g.Mortality.eq('alive')].merge(nxt,on=['Individual','Month'],validate='1:1')
    visits=visits[visits.next.isin(['alive','dead'])].copy()
    visits['died']=visits.next.eq('dead')
    visits['zero']=visits['Total Leaf #'].eq(0)
    visits['recorded']=visits['Total Leaf #'].notna()
    visits['event_with_record']=visits.died & visits.recorded
    visits['hit_death']=visits.zero & visits.died
    visits['block']=visits.Block.str[0]
    key=['Age','Competition Treatment','block','Month']
    cells=visits.groupby(key).agg(n=('died','size'),dead=('died','sum'),leaves_measured=('recorded','sum'),
        deaths_with_leaf_count=('event_with_record','sum'),zero_leaves=('zero','sum'),dead_next_when_zero=('hit_death','sum')).reset_index()
    cells.to_csv(OUT/'leaf_censuses.csv',index=False)
    # Predict the held-out block from peer blocks, matching exact calendar month, age and treatment.
    # Equal weight per common month and treatment, fixed across the two ages.
    rows=[]
    for block in sorted(cells.block.unique()):
        test=cells[cells.block==block].copy()
        train=cells[cells.block!=block].groupby(['Age','Competition Treatment','Month'])[
            ['zero_leaves','leaves_measured']].sum().reset_index()
        test=test.merge(train,on=['Age','Competition Treatment','Month'],suffixes=('_v','_m'))
        test=test[(test.leaves_measured_m>0)&(test.n>0)].copy()
        test['pred']=test.zero_leaves_m/test.leaves_measured_m
        test['obs']=test.dead/test.n
        test['complete']=test.groupby(['Competition Treatment','Month']).Age.transform('nunique')==2
        for treatment,h in test[test.complete].groupby('Competition Treatment'):
            for age,q in h.groupby('Age'):
                rows.append(dict(block=block,competition=treatment,age=age,n_months=len(q),
                    pred=q.pred.mean(),observed=q.obs.mean()))
    pd.DataFrame(rows).to_csv(OUT/'leaf_transfer.csv',index=False)
    print(cells[['n','dead','leaves_measured','deaths_with_leaf_count','zero_leaves','dead_next_when_zero']].sum().to_string())
    print(pd.DataFrame(rows).round(3).to_string(index=False))
