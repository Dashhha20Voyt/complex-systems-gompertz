"""Independent checks for report numbers and the two-horizon minimax bound."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from exact import rational_rank

ROOT = Path(__file__).resolve().parent
def read(n):
    return pd.read_csv(ROOT/(n+'.csv'))

def check():
    exact = read('exact').set_index('id')
    check2 = read('matrix_check').set_index('id').loc[exact.index]
    assert len(exact)==2945 and exact.species.nunique()==427
    assert (exact.ties>0).sum()==777 and (exact.distinct>0).sum()==621
    assert (exact.last_split>2).sum()==134
    assert exact.loc[exact.opposite>0,'species'].nunique()==7
    assert (exact.max_gap5>10+1e-8).sum()==152
    assert (exact.scalar_error10max>1+1e-8).sum()==2206
    assert (exact.sufficient<=3).sum()==2865 and exact.certified_error.max()<=1+1e-8
    assert np.allclose(exact.max_gap5,check2.equal_5gap,atol=1e-8)
    pairs = read('exact_pairs')
    g = pairs[pairs.id==243383].iloc[0]
    assert np.allclose([g.a_q2,g.b_q2,g.a_S5,g.b_S5],[.31,.07615384615384615,.2355695706,.6770418403])
    assert abs(g.b_q2-(9*.12+65*.09)/91)<1e-12
    assert abs(.8*.5+.2-.6)<1e-12 and abs(.7*.5+.1-.45)<1e-12
    curves = read('stage_curves')
    rng = np.random.default_rng(907)
    for _ in range(100):
        a = rng.integers(-10,11,size=(7,5))
        a[:,3] = a[:,1]+2*a[:,2]
        assert rational_rank(a.tolist())==np.linalg.matrix_rank(a)
    for ident in list(rng.choice(exact.index,100,replace=False))+[243383]:
        s = curves[curves.id==ident]
        n = len(s)
        # Maximize the fifth-year survival difference of two mixtures
        # having equal first-year survival. No convex hull code is shared.
        A = np.vstack([np.r_[np.ones(n),np.zeros(n)],np.r_[np.zeros(n),np.ones(n)],np.r_[s.S1,-s.S1]])
        result = linprog(np.r_[-s.S5,s.S5],A_eq=A,b_eq=[1.,1.,0.],method='highs')
        assert result.success
        assert abs(-50*result.fun-exact.loc[ident,'scalar_error5'])<1e-5
    errors = read('species_errors').groupby('model').mae.mean()
    assert np.allclose(errors[['constant','gompertz','weibull','linear']],[1.467448,3.784095,1.693788,4.047218],atol=1e-5)
    scores = read('scores')
    assert set(scores.n)=={575,488,39355,161361,5767}
    for _,g in read('random_groups').groupby(['sample','model']):
        first = g.iloc[0]
        ref = scores[(scores['sample']=='mouse_'+first['sample']+'_facility')&(scores.model==first.model)]
        assert abs(first.loss-ref.loss.iloc[0])<1e-10
    log = (ROOT/'lean-check.txt').read_text(encoding='utf8')
    source = (ROOT/'Reserve.lean').read_bytes()
    assert hashlib.sha256(source).hexdigest() in log and 'Exit 0' in log
    assert 'sorryAx' not in log and b'sorry' not in source
    print('Passed: counts, Geum transitions, network example, independent rank checks, 101 LP comparisons, prediction scores, Lean source digest.')

if __name__=='__main__':
    check()

