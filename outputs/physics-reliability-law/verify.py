"""Verify the finite-history bound, the parity witnesses and archived biological counts."""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent


def basis(n, order):
    states = np.array(list(product((0, 1), repeat=n)), dtype=int)
    rows = [np.ones(len(states))]
    for k in range(1, order + 1):
        for indices in combinations(range(n), k):
            rows.append(np.prod(states[:, indices], axis=1))
    return states, np.array(rows)


def radius_by_approximation(A, phi):
    n = len(phi)
    design = np.vstack((A.T, -A.T))
    c = [0.] * len(A) + [1.]
    result = linprog(c, A_ub=np.column_stack((design, -np.ones(2*n))),
                     b_ub=np.r_[phi, -phi], bounds=[(None,None)]*len(A) + [(0,None)])
    assert result.success, result.message
    return result.fun


def radius_by_two_laws(A, phi):
    n = len(phi)
    total = np.r_[np.ones(n),np.zeros(n)]
    constraints = np.vstack((np.column_stack((A,-A)),total))
    result = linprog(np.r_[-phi,phi], A_eq=constraints, b_eq=np.r_[np.zeros(len(A)),1.])
    assert result.success, result.message
    return -result.fun/2


def bounds_at(A, phi, m):
    low = linprog(phi,A_eq=A,b_eq=m)
    high = linprog(-phi,A_eq=A,b_eq=m)
    assert low.success and high.success
    return low.fun, -high.fun


def verify_math():
    states, A = basis(3,2)
    phi = states.prod(axis=1)
    for parity, expected in ((0,0),(1,.25)):
        w = (states.sum(axis=1)%2==parity).astype(float)/4
        assert np.array_equal(A@w,[1,.5,.5,.5,.25,.25,.25])
        assert phi@w==expected
    assert np.allclose(bounds_at(A,phi,A@w),(0,.25))
    assert np.isclose(radius_by_approximation(A,phi),1/8)
    rng = np.random.default_rng(814)
    checked = 0
    for n in (2,3,4):
        for order in range(n+1):
            _, A = basis(n,order)
            for _ in range(8):
                phi = rng.integers(0,2,size=2**n).astype(float)
                approx = radius_by_approximation(A,phi)
                width = radius_by_two_laws(A,phi)
                assert np.isclose(approx,width,atol=1e-9)
                w = rng.dirichlet(np.ones(len(phi)))
                lo,hi = bounds_at(A,phi,A@w)
                assert lo-1e-9<=phi@w<=hi+1e-9 and hi-lo<=2*width+1e-9
                checked += 1
    print("Parity examples and fixed-moment bounds verified; pairs of linear programs:",checked)


def verify_archived_examples():
    prev = OUT.parent/"reserve-heldout"
    sys.path.insert(0,str(prev))
    from check import MOUSE, INPUTS, mice
    from hashlib import sha256
    assert sha256(MOUSE.read_bytes()).hexdigest()==INPUTS[MOUSE]
    data,_ = mice()
    group = data[(data.env=="cohort7/DalU/N/RMH_3000/F") & (data.arm=="V")]
    assert len(group)==39
    assert set(group["mask"])<={1,2,4}
    impaired = group.s.eq(1)
    died = group["mask"].eq(1)
    fp,fn = int((impaired & ~died).sum()),int((~impaired & died).sum())
    assert (int(impaired.sum()),int(died.sum()),fp,fn)==(17,7,14,4)
    print("Mouse records, held-out first 365 days. Mismatch:",Fraction(fp+fn,len(group)))
    with (OUT.parent/"lethal-combinations/fir_validation.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if r["sample"]=="standardized" and r["split"]=="B")
    assert [int(row[k]) for k in ("both","deaths","survivors","missing")]==[10,7,3,0]
    print("Fir records, held-out matched plots. Deaths among 10 with both markers:",row["deaths"])


if __name__=="__main__":
    verify_math()
    verify_archived_examples()
