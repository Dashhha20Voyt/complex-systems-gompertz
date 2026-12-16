"""Observed damage sets, monotone structural failure and minimal witnesses."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

D = Path(__file__).resolve().parent
levels = (.25, .50, .75)
rng = np.random.default_rng(94231)

class Forest:
    """Track ordered connected pairs under node additions."""
    def __init__(self, neighbors):
        self.adj = neighbors
        self.parent = [-1] * len(neighbors)
        self.size = [0] * len(neighbors)
        self.pairs = 0

    def root(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def add(self, i, limit=None):
        roots = {self.root(j) for j in self.adj[i] if self.parent[j] >= 0}
        total = 1 + sum(self.size[j] for j in roots)
        delta = total*(total-1) - sum(self.size[j]*(self.size[j]-1) for j in roots)
        if limit is not None and self.pairs + delta > limit:
            return False
        self.pairs += delta
        self.parent[i] = i
        self.size[i] = total
        for j in roots:
            self.parent[j] = i
        return True

def sequence(adj, order):
    state = Forest(adj)
    curve = [0]
    for i in reversed(order.tolist()):
        state.add(i)
        curve.append(state.pairs)
    return np.asarray(curve[::-1])

def witness(adj, failed, limit):
    state = Forest(adj)
    for i in np.flatnonzero(~failed):
        state.add(i)
    assert state.pairs <= limit
    for i in rng.permutation(np.flatnonzero(failed)):
        state.add(i, limit)
    cut = np.flatnonzero(np.asarray(state.parent)<0)
    assert all(not state.add(i, limit) for i in cut)
    return cut

def crossing(curve, limit):
    return int(np.flatnonzero(curve<=limit)[0])

def main():
    nodes = pd.read_csv(D/'nodes.csv.gz')
    edges = pd.read_csv(D/'edges.csv.gz')
    rows, cuts, histories = [], [], []
    for leaf, v in nodes.groupby('leaf'):
        e = edges[edges.leaf==leaf]
        adj = [[] for _ in range(len(v))]
        for i,j in zip(e.i,e.j):
            adj[i].append(j)
            adj[j].append(i)
        degree = np.array(list(map(len,adj)))
        widths = np.searchsorted(v.v.quantile([.25,.5,.75]),v.v)
        strata = degree*4+widths
        blocks = [np.flatnonzero(strata==key) for key in np.unique(strata)]
        lo,hi = v.lower.iloc[0],v.upper.iloc[0]
        stress = np.where(v.delta.eq(1),np.clip((v.t-lo)/(hi-lo),0,1),np.inf)
        order = np.argsort(stress,kind='stable')
        observed = sequence(adj,order)
        initial = observed[0]
        assert initial>0
        count = np.isfinite(stress).sum()
        # Never order tied events when locating observed crossings.
        ranks = np.r_[0,np.flatnonzero(np.diff(stress[order[:count]])!=0)+1,count]
        draws = {'uniform':[], 'matched':[]}
        for rep in range(199):
            draws['uniform'].append(sequence(adj,rng.permutation(len(v))))
            perm = np.arange(len(v))
            for ix in blocks:
                perm[ix] = rng.permutation(ix)
            draws['matched'].append(sequence(adj,perm[order]))
        draws = {k:np.stack(x) for k,x in draws.items()}
        for level in levels:
            limit = initial*level
            ranks_hit = ranks[observed[ranks]<=limit]
            hit = len(ranks_hit)>0
            k = int(ranks_hit[0]) if hit else int(count)
            time = stress[order[k-1]] if hit else np.nan
            key = dict(leaf=leaf,species=leaf.split('_')[0],remaining=level)
            row = dict(**key,n=len(v),initial_pairs=initial//2,failed_end=count,
                       hit=int(hit),time=time,removed=k,fraction=observed[k]/initial)
            for name,curves in draws.items():
                row[name+'_mean'] = curves[:,k].mean()/initial
                row[name+'_hit'] = np.mean(curves[:,k]<=limit)
                row[name+'_end'] = np.mean(curves[:,count]<=limit)
            sizes = []
            if hit:
                failed = stress<=time
                assert failed.sum()==k
                for rep in range(6):
                    cut = witness(adj,failed,limit)
                    sizes.append(len(cut))
                    cuts.append(dict(**key,run=rep,size=len(cut),nodes_zero_based=' '.join(map(str,cut))))
            row['smallest_found'] = min(sizes,default=np.nan)
            row['largest_found'] = max(sizes,default=np.nan)
            rows.append(row)
            for step in range(1,11):
                m = int((stress<=step/10+1e-12).sum())
                histories.append(dict(**key,step=step,removed=m,retained=observed[m]/initial,
                    actual=int(observed[m]<=limit),matched=np.mean(draws['matched'][:,m]<=limit)))
    for name,data in [('cuts',rows),('witnesses',cuts),('paths',histories)]:
        pd.DataFrame(data).to_csv(D/(name+'.csv'),index=False)
    print(pd.DataFrame(rows).groupby('remaining')[['hit','uniform_end','matched_end']].mean())

if __name__=='__main__':
    main()

