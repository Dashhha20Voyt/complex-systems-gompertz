"""Recompute the audit counts from the project tables. No models are retrained."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[1]
def read(name):
    return pd.read_csv(root/(name+'.csv'),low_memory=False)
assert len(read('viability/catalogue'))==49548 and len(read('viability/reading'))==144
papers=read('bernard/review')
assert len(papers)==25 and papers.work_group.nunique()==22
atlas=read('atlas/species')
assert atlas[atlas.named & atlas.annual.gt(0)].groupby('db').size().to_dict()==dict(animal=49,plant=378)
st=read('stage-transfer/matrices').query("db=='plant' and kind=='Individual' and t==5 and n>=2")
assert len(st)==1142 and ((st.lo < -1)&(st.hi>1)).sum()==557
leaf=read('joint-failure/leaf_pairs').query("variant=='all'")
assert len(leaf)==48 and round(leaf.near.sum()/leaf.expected_near.sum(),2)==1.68
age=read('observed-renewal/age_rates')
assert len(age)==34 and age.species.nunique()==17 and age.gain_vs_common.gt(0).sum()==27
pine=read('observed-renewal/age_comparison').query("species=='Pinus contorta'").sort_values('quartile')
assert np.allclose(pine[['specific','y']].diff().iloc[-1].to_numpy()*100,[.42,13.46],atol=.006)
prefix='biological-validation/'
rates=read(prefix+'rates')
loss=rates.pivot(index='species',columns='model',values='loss')
assert len(loss)==25 and (loss.full<loss.ind).sum()==22 and (loss.full<loss.net).sum()==20
full=rates[rates.model=='full']
assert (full.lam<0).sum()==24 and (full.gamma<0).sum()==22
assert full.pairs.sum()==65230 and full.testpairs.sum()==44390
stability=read(prefix+'stability').groupby('species').lam.agg(['min','max'])
assert ((stability['min']<0)&(stability['max']>0)).sum()==4
g=read(prefix+'gaps').query("analysis=='main'")
for region,n,k,hit in [('local',22,41550,14),('away',14,72848,8)]:
    group=g[(g.area==region)&~g.species.isin(['Mus musculus','Homo sapiens','Plantago lanceolata'])]
    assert len(group)==n and group.n.sum()==k and (group.full*group.gap>0).sum()==hit
    assert (group.exposure*group.gap>0).sum()==hit
assert np.allclose(g[g.species=='Pseudotsuga menziesii'].sort_values('area').gap,[.091936,-.081441],atol=.00001)
plant=g[g.species=='Plantago lanceolata'].iloc[0]
assert np.allclose([plant.gap,plant.full,plant['max']],[.4739,-.0174,.3176],atol=.0001)
assert np.isclose(read(prefix+'plant_test').two_sided.iloc[-1],1/240)
follow=read(prefix+'follow').set_index('species')
trees=follow[(follow.t1>8)&(follow.n>=100)]
assert len(trees)==17 and trees.n.sum()==13108
assert (trees.obsratio>1).sum()==15 and (trees.obsratio_lo>1).sum()==6 and (trees.fitratio<1).all()
rules=read('rule-test/all_rules')
assert len(rules)==450 and rules.groupby('species').rule.nunique().eq(18).all()
r=rules[rules.species.isin(trees.index)]
assert r.ratio.notna().sum()==159 and (r.ratio.notna()==(r.ceiling>r.target)).all()
best=r.groupby('species').ratio.max()
assert best.lt(1).all() and (best<trees.obsratio).all() and (best<trees.obsratio_lo).sum()==9
print('Audit checks passed.')

