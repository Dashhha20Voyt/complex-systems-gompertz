"""Compare survival predictions of reproductive starting stages within published matrices."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
source = pd.read_csv(OUT.parent/'stage-transfer'/'matrices.csv')
# The saved t=5 rows contain model survival at years 0 through 6.
d = source[source.t.eq(5) & source.n.ge(2)]
assert not d.duplicated(['db','id']).any()
rows = []
for r in d.itertuples():
    s = np.asarray(json.loads(r.survival))
    stages = json.loads(r.stages)
    assert s.shape == (7,len(stages))
    assert np.allclose(s[0],1) and np.max(np.diff(s,axis=0)) < 1e-10
    change = (1-s[6]/s[5])-(1-s[1])
    for i,j in combinations(range(len(stages)),2):
        diff = abs(s[1:6,i]-s[1:6,j])
        rows.append((r.db,r.id,r.species,r.study,i,j,stages[i],stages[j],
                     s[1,i],s[1,j],s[5,i],s[5,j],diff[0],diff.max(),change[i],change[j]))
pairs = pd.DataFrame(rows,columns='db id species study i j stage_i stage_j S1i S1j S5i S5j first max5 change_i change_j'.split())
pairs.to_csv(OUT/'stage-pairs.csv.gz',index=False)
stats = []
for db,g in pairs.groupby('db'):
    for eps in [.01,.02,.05]:
        one = g[g['first'] <= eps+1e-12]
        lost = one[one.max5 > eps+1e-12]
        stats.append(dict(db=db,tolerance=eps,all_matrices=g.id.nunique(),all_pairs=len(g),
                          close1_pairs=len(one),different_by5_pairs=len(lost),
                          close1_matrices=one.id.nunique(),different_by5_matrices=lost.id.nunique(),
                          close1_studies=one.study.nunique(),different_by5_studies=lost.study.nunique(),
                          close1_species=one.species.nunique(),different_by5_species=lost.species.nunique()))
summary = pd.DataFrame(stats)
summary.to_csv(OUT/'counts.csv',index=False)
eligible = pairs[pairs['first'].le(.02+1e-12) & pairs.S5i.ge(.01) & pairs.S5j.ge(.01)].copy()
eligible['opposite']=(eligible[['change_i','change_j']].min(axis=1)<-.01-1e-12) & (eligible[['change_i','change_j']].max(axis=1)>.01+1e-12)
counts=[]
for db,g in eligible.groupby('db'):
    h=g[g.opposite]
    counts.append(dict(db=db,pairs=len(g),opposite=len(h),matrices=g.id.nunique(),opposite_matrices=h.id.nunique(),studies=g.study.nunique(),opposite_studies=h.study.nunique()))
pd.DataFrame(counts).to_csv(OUT/'risk-direction.csv',index=False)
print(summary[summary.tolerance.eq(.02)].to_string(index=False))
print(pd.DataFrame(counts).to_string(index=False))
