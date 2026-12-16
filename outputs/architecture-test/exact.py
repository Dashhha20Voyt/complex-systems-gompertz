"""Apply the finite survival criterion with integer arithmetic.
Read each stored number as its shortest round-trip decimal. Normalize any
column slightly over one as in the original selection, using exact fractions.
"""
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from matrix_test import load, ROOT

def rational_rank(rows):
    """Fraction-free elimination, dividing out the common factor at each pivot."""
    from math import gcd
    pivots = {}
    for row in rows:
        v = list(row)
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = v
                break
            p = pivots[j]
            v = [p[j]*a-v[j]*b for a,b in zip(v,p)]
            factor = gcd(*v)
            if factor>1:
                v = [x//factor for x in v]
    return len(pivots)

def scalar_error(x,y):
    """Half the largest vertical slice of the convex hull of (x_i,y_i).
    Slice widths are piecewise linear with knots at the observed abscissae.
    At a knot each extreme is a point or a two-point mixture.
    """
    best = 0.
    for z in np.unique(x):
        values = list(y[x==z])
        for i in np.flatnonzero(x<z):
            for j in np.flatnonzero(x>z):
                weight = (z-x[i])/(x[j]-x[i])
                values.append(y[i]+(y[j]-y[i])*weight)
        best = max(best,(max(values)-min(values))/2)
    return best

def practical(S,active,denominator):
    # Numerical ten-step comparison, distinct from the exact infinite-horizon rank.
    curves = np.array([[float(F(S[k][i],denominator**k)) for k in range(11)] for i in active])
    x = np.array([S[1][i] for i in active],dtype=object)
    errors = [scalar_error(x,curves[:,k]) for k in range(2,11)]
    selected = [0]
    while True:
        X = curves[:,selected]
        weights = np.linalg.lstsq(X,curves,rcond=None)[0]
        residual = np.max(abs(X@weights-curves),axis=0)
        if residual.max()<=.01+1e-12:
            break
        nxt = int(residual.argmax())
        assert nxt not in selected
        selected.append(nxt)
    for k,i in enumerate(active):
        yield dict(index=i+1,**{f'S{j}':v for j,v in enumerate(curves[k])})
    yield dict(scalar_error5=100*errors[3],scalar_error10max=100*max(errors),
               sufficient=len(selected)-1,horizons=' '.join(map(str,selected[1:])),
               certified_error=100*float(residual.max()))

def audit(matrix,classes,info):
    rows = []
    for col in matrix.T:
        values = [F(str(float(x))) for x in col]
        mass = max(F(1),sum(values))
        rows.append([x/mass for x in values])
    denominator = lcm(*(x.denominator for row in rows for x in row))
    B = [[int(x*denominator) for x in row] for row in rows]
    n = len(B)
    S = [[1]*n]
    for _ in range(max(n-1,10)):
        S.append([sum(x*y for x,y in zip(row,S[-1])) for row in B])
    active = [i for i,v in enumerate(classes.MatrixClassOrganized) if v=='active' and S[1][i]>0]
    signatures = [tuple(S[k][i] for k in range(n)) for i in active]
    result = dict(info,states=n,active=len(active),first_classes=len({S[1][i] for i in active}),
                  full_classes=len(set(signatures)),ties=0,distinct=0,opposite=0,
                  max_gap5=0.,max_gap10=0.,last_split=0)
    result['linear_coordinates'] = rational_rank(signatures)-1 if active else None
    result['rank_all'] = rational_rank(S[:n])
    stage_rows = list(practical(S,active,denominator))
    result.update(stage_rows.pop())
    assert not active or 0 <= result['linear_coordinates'] < result['full_classes']
    examples = []
    for i,j in combinations(active,2):
        if S[1][i]!=S[1][j]:
            continue
        result['ties'] += 1
        first = next((k for k in range(2,n) if S[k][i]!=S[k][j]),None)
        if first is None:
            assert all(s[i]==s[j] for s in S)
            continue
        result['last_split'] = max(result['last_split'],first)
        result['distinct'] += 1
        q = 1-F(S[1][i],denominator)
        changes = [1-F(S[2][k],denominator*S[1][k])-q for k in (i,j)]
        opposite = min(changes)<-F(1,100) and max(changes)>F(1,100)
        result['opposite'] += int(opposite)
        for h in (5,10):
            gap = F(abs(S[h][i]-S[h][j]),denominator**h)
            key = 'max_gap'+str(h)
            result[key] = max(result[key],100*float(gap))
        item = dict(info,i=i+1,j=j+1,first_split=first,q_exact=str(q),opposite=opposite)
        for k,letter in [(i,'a'),(j,'b')]:
            item[letter+'_stage'] = str(classes.MatrixClassAuthor.iloc[k])
            item[letter+'_q1'] = float(q)
            item[letter+'_q2'] = float(1-F(S[2][k],denominator*S[1][k]))
            for h in range(1,11):
                item[letter+'_S'+str(h)] = float(F(S[h][k],denominator**h))
        examples.append(item)
    assert (result['full_classes']>result['first_classes'])==(result['distinct']>0)
    return result,examples,[dict(id=info['id'],**r) for r in stage_rows]

def main(folder):
    selected = pd.read_csv(ROOT/'matrix_selection.csv').set_index('id')
    rows,examples,stages = [],[],[]
    for kind in ['plant','animal']:
        d = load(folder,kind)
        for i,ident in enumerate(d['metadata'].MatrixID):
            ident = int(ident)
            if ident not in selected.index:
                continue
            info = selected.loc[ident].to_dict()
            if info['db']!=kind:
                continue
            info['id'] = ident
            row,ex,stage = audit(np.array(d['mat'][i]['matU'],float),d['matrixClass'][i],info)
            stages.extend(stage)
            rows.append(row)
            examples.extend(ex)
    t = pd.DataFrame(rows)
    assert len(t)==2945 and t.id.is_unique
    t.to_csv(ROOT/'exact.csv',index=False)
    pd.DataFrame(stages).to_csv(ROOT/'stage_curves.csv',index=False)
    pairs = pd.DataFrame(examples)
    pairs.to_csv(ROOT/'exact_pairs.csv',index=False)
    print(pairs[pairs.opposite][['id','species','q_exact']].to_string(index=False))
    for k,g in t.groupby('db'):
        for col,threshold in [('active',1),('ties',0),('distinct',0),('opposite',0),
                              ('max_gap5',10+1e-10),('max_gap10',10+1e-10),('last_split',2)]:
            v=g[g[col]>threshold]
            print(k,col,len(v),v.species.nunique())
        print('last',g.last_split.max(),'classes',g[['first_classes','full_classes','active']].sum().to_dict())

if __name__=='__main__':
    main(Path(sys.argv[1]))

