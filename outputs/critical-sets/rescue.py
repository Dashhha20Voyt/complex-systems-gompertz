"""Counterfactual restoration on observed damaged graphs. No repair probabilities fitted."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from predict_graph import D, pair_count
from cut import Forest

def singles(adj,failed,limit):
    state=Forest(adj)
    for i in np.flatnonzero(~failed):
        state.add(i)
    assert state.pairs<=limit
    wins=[]
    for i in np.flatnonzero(failed):
        roots={state.root(j) for j in adj[i] if not failed[j]}
        sizes=[state.size[j] for j in roots]
        n=1+sum(sizes)
        gain=n*(n-1)-sum(s*(s-1) for s in sizes)
        if state.pairs+gain>limit:
            wins.append(i)
    return wins

nodes=pd.read_csv(D/'nodes.csv.gz')
edges=pd.read_csv(D/'edges.csv.gz')
w=pd.read_csv(D/'witnesses.csv').query('remaining==0.5')
rng=np.random.default_rng(312584)
records=[]
for row in pd.read_csv(D/'cuts.csv',float_precision='round_trip').query('remaining==0.5 and hit==1').itertuples():
    v=nodes[nodes.leaf==row.leaf]
    e=edges[edges.leaf==row.leaf]
    g=csr_matrix((np.ones(len(e)),(e.i,e.j)),shape=(len(v),len(v)))
    g=g+g.T
    adj=[g.indices[a:b] for a,b in zip(g.indptr,g.indptr[1:])]
    z=np.clip((v.t-v.lower)/(v.upper-v.lower),0,1)
    failed=(v.delta.eq(1)&z.le(row.time)).to_numpy()
    assert failed.sum()==row.removed
    # pair_count counts both orders. At 50% the cutoff equals the initial unordered count.
    limit=row.initial_pairs
    subset=w[w.leaf==row.leaf].sort_values(['size','run']).iloc[0]
    minimal=np.zeros(len(v),bool)
    minimal[list(map(int,subset.nodes_zero_based.split()))]=True
    assert (minimal<=failed).all()
    assert len(singles(adj,minimal,limit))==minimal.sum()
    solo=singles(adj,failed,limit)
    for p in [.2,.5]:
        trials=500
        # Integrate paths containing a sufficient single repair analytically.
        # Simulate the remaining paths conditional on no such repair.
        rest=failed.copy()
        rest[solo]=False
        upper=(1-p)**len(solo)
        failures=0
        decisive=0
        for draws in rng.random((trials,rest.sum())):
            alive=~failed
            alive[rest]=draws<p
            if pair_count(g,alive)<=limit:
                failures+=1
                decisive+=len(singles(adj,~alive,limit))
        f=failures/trials
        records.append(dict(leaf=row.leaf,species=row.species,failed=row.removed,smallest=minimal.sum(),
            solo=len(solo),p=p,minimal_failure=(1-p)**minimal.sum(),upper=upper,trials=trials,
            conditional_failures=failures,estimated_failure=upper*f,multi_rescue=upper*(1-f),
            decisive_total=decisive,effective_count=decisive/failures if failures else np.nan,
            mcse=upper*np.sqrt(f*(1-f)/trials),mcse_bound=upper/(2*np.sqrt(trials))))
out=pd.DataFrame(records)
out.to_csv(D/'rescue.csv',index=False)
print(out.groupby('p')[['solo','upper','estimated_failure','multi_rescue']].agg(['mean','median']))
print(out.query('p==0.2').solo.value_counts())
print(out[out.leaf=='casarb_casarb2_leaf'].to_string(index=False))

