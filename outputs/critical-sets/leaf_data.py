"""Additional structural FPT test, not a physiological death endpoint.
Ten equal stress bands in each published observation window. Train on six species.
Forward simulation never reads future outcomes. Graph and stress window assumed known.
"""
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.optimize import minimize
from pathlib import Path
D=Path(__file__).resolve().parent
v=pd.read_csv(D/'nodes.csv.gz');e=pd.read_csv(D/'edges.csv.gz')
def largest(A,alive):
    if not alive.any():return 0
    # Zero both ends incident to a failed segment. Isolated failed nodes have size 1.
    B=A.copy();B.data*=alive[B.indices]&np.repeat(alive,np.diff(B.indptr));B.eliminate_zeros()
    return np.bincount(connected_components(B,directed=True,connection='weak')[1]).max()
def features(z,A,d,W,lo,hi,k):
    n=len(d);level=lo+(hi-lo)*(k+1)/10
    return [np.broadcast_to(t,z.shape) for t in (W,np.log1p(d),level,level**2,(hi-lo),k/10,z.mean(axis=1,keepdims=True),(A@z.astype(float).T).T/np.maximum(d,1))]
leaves={};train=[];target=[];names=[]
for name,h in v.groupby('leaf'):
    b=e[e.leaf==name];n=len(h)
    A=csr_matrix((np.ones(len(b)),(b.i,b.j)),shape=(n,n));A=A+A.T
    d=np.asarray(A.sum(axis=1)).ravel();W=np.log1p(h.v.to_numpy())
    lo=h.lower.iloc[0]/100;hi=h.upper.iloc[0]/100
    # Keep authors' event indicator. Allocate out-of-window events to nearest end bin.
    times=np.clip(np.ceil((h.t.to_numpy()/100-lo)/(hi-lo)*10-1e-10),1,10)
    leaves[name]=(A,d,W,lo,hi,times)
    for k in range(10):
        z=(times<=k)[None,:];use=~z[0]
        train.append(np.column_stack([x[0,use] for x in features(z,A,d,W,lo,hi,k)]))
        target.append((times[use]==k+1).astype(float));names.extend([name.split('_')[0]]*use.sum())
