"""Forward prediction with the already estimated leave-species-out node rates."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit,ndtri
from scipy.sparse import csr_matrix,eye,diags
from scipy.sparse.csgraph import connected_components
D=Path(__file__).resolve().parent

def pair_count(graph,alive):
    g=graph.copy()
    g.data*=alive[g.indices]&np.repeat(alive,np.diff(g.indptr))
    g.eliminate_zeros()
    labels=connected_components(g,directed=True,connection='weak')[1]
    sizes=np.bincount(labels)
    return sizes@(sizes-1)

def run():
    nodes=pd.read_csv(D/'nodes.csv.gz')
    edges=pd.read_csv(D/'edges.csv.gz')
    rates=pd.read_csv(D/'connectivity_rates.csv')
    shocks=pd.read_csv(D/'sync_rates.csv')
    observed=pd.read_csv(D/'paths.csv')
    records=[]
    for index,(leaf,v) in enumerate(nodes.groupby('leaf')):
        species=leaf.split('_')[0]
        e=edges[edges.leaf==leaf]
        graph=csr_matrix((np.ones(len(e)),(e.i,e.j)),shape=(len(v),len(v)))
        graph=graph+graph.T
        degree=np.asarray(graph.sum(axis=1)).ravel()
        B=eye(len(v))+diags(1/np.sqrt(np.maximum(degree,1)))@graph
        B=(diags(1/np.sqrt(1+(degree>0).astype(float)))@B).tocsr()
        coef=rates[(rates.excluded==species)&(rates.model=='neighbors')].iloc[0]
        alpha=shocks[shocks.excluded==species].alpha.item()
        initial=pair_count(graph,np.ones(len(v),bool))
        low,high=v.lower.iloc[0]/100,v.upper.iloc[0]/100
        span=high-low
        offset=coef.intercept+coef.width*np.log1p(v.v.to_numpy())+coef.degree*np.log1p(degree)+coef.span*span
        for model in ['independent','shared']:
            rng=np.random.default_rng(7441+index)
            lost=np.zeros((240,len(v)),bool)
            for k in range(10):
                stress=low+span*(k+1)/10
                local=(graph@lost.astype(float).T).T/np.maximum(degree,1)
                logit=(offset+coef.stress*stress+coef.stress2*stress**2+coef.step*k/10+
                       coef.damaged*lost.mean(axis=1,keepdims=True)+coef.local*local)
                noise=rng.normal(size=lost.shape)
                use=rng.random(len(noise))<alpha
                if model=='shared':
                    noise[use]=(B@noise[use].T).T
                lost|=noise<ndtri(expit(logit))
                fraction=np.array([pair_count(graph,~row)/initial for row in lost])
                for limit in [.25,.5,.75]:
                    hit=fraction<=limit
                    records.append(dict(leaf=leaf,step=k+1,remaining=limit,model=model,
                                        predicted=hit.mean(),half1=hit[:120].mean(),half2=hit[120:].mean()))
    scores=pd.DataFrame(records).merge(observed,on=['leaf','step','remaining'],validate='m:1')
    ref=observed.groupby(['step','remaining']).actual.transform('sum')
    same=observed.groupby(['step','remaining','species']).actual.transform('sum')
    count=observed.groupby(['step','remaining','species']).actual.transform('size')
    observed['empirical']=(ref-same)/(48-count)
    scores=scores.merge(observed[['leaf','step','remaining','empirical']],on=['leaf','step','remaining'],validate='m:1')
    scores['brier']=(scores.actual-scores.predicted)**2
    scores['reference_brier']=(scores.actual-scores.empirical)**2
    scores.to_csv(D/'graph_predictions.csv',index=False)
    print(scores.groupby(['remaining','model'])[['brier','reference_brier']].mean())
if __name__=='__main__':run()

