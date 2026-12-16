"""Audit disjoint groups, recompute first-passage probabilities and export the matrices."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.linalg import expm
from prepare import OUT,HUMAN,MOUSE
from network import generator,names,validate
from predict import kingdom

def main(folder):
    validate()
    base=pd.read_csv(folder/'base23.csv')
    pairs=pd.read_csv(folder/'pairs23.csv')
    test=pd.read_csv(folder/'frozen23.csv').set_index('row')
    rates=pd.read_csv(OUT/'rates.csv').set_index('species')
    counts=pd.read_csv(OUT/'counts.csv').set_index('species')
    assert set(test.index)==set(base.index[~base.train])
    assert not set(test.cluster)&set(pairs[pairs.train].cluster)
    assert not set(test.cluster)&set(base[base.train].cluster)
    for row in pd.read_csv(OUT/'transfer_parameters.csv').itertuples():
        donors=row.donors.split(' | ')
        assert row.target not in donors
        if row.mode=='kingdom':assert all(kingdom(x)!=kingdom(row.target) for x in donors)
    assert len(rates)==24 and counts.known.sum()==41983 and counts.deaths.sum()==6987
    assert counts.from_better.sum()==456 and rates.train.sum()==64412
    labels={HUMAN:['hepatomegaly','spider angiomas','edema'],MOUSE:['coat','movement','eyes']}
    rows=[]
    for sp,g in test.groupby('species'):
        row=rates.loc[sp]
        Q=generator(row[names].to_numpy(float))
        assert np.allclose(Q.sum(axis=1),0)
        # Recompute using a transient submatrix rather than an absorbing eighth row.
        for dt,part in g.groupby('dt'):
            p=np.r_[1-expm(Q[:7,:7]*dt).sum(axis=1),1.]
            assert np.allclose(p[part.z],part.hit3_net,atol=1e-10)
        state=labels.get(sp,['crown ratio <30%','crown class 4 or 5','positive cull'])
        for i in range(1,4):
            B=[row[f'B{i}{j}'] if i!=j else 0. for j in range(1,4)]
            rows.append(dict(species=sp,target=i,sign=state[i-1],d=row[f'd{i}'],s=row[f's{i}'],
                             B_i1=B[0],B_i2=B[1],B_i3=B[2],max_recovery=row[f's{i}']+sum(B)))
    pd.DataFrame(rows).to_csv(OUT/'matrices.csv',index=False,encoding='utf-8-sig')
    a=pd.read_csv(OUT/'intervals.csv')
    assert len(a)==312 and a.groupby('species').failed.max().sum()==1
    assert np.allclose(a.repeats+a.failed,200)
    print('24 species. Splits, donors, gradient, risk, counts and interval tables checked.')
if __name__=='__main__':main(Path(sys.argv[1]))

