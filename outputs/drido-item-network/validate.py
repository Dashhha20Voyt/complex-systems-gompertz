"""Numerical and cohort-integrity checks; run after fits and mortality."""
import numpy as np
import pandas as pd
from scipy.optimize._numdiff import approx_derivative
from network import OUT, loss, pairs
from mortality import endpoints, DIETS


if __name__=="__main__":
    rng=np.random.default_rng(42)
    n,k=11,4
    x=rng.integers(2,size=(n,k)).astype(float)
    y=rng.integers(2,size=(n,k)).astype(float)
    w=np.arange(n)%2
    dt=rng.uniform(.8,1.1,(n,1))
    pars=rng.uniform(.05,1.,k*(k+3))
    f=lambda p:loss(p,x,y,w,dt,10)
    err=np.max(abs(f(pars)[1]-approx_derivative(lambda p:f(p)[0],pars)))
    assert err<1e-6
    print("Maximum gradient error",err)
    p,items=pairs()
    e=endpoints()
    assert not p.duplicated(["MouseID","wave"]).any()
    assert len(e)==937 and len(p)==1537 and p.MouseID.nunique()==834
    assert not e.groupby("MouseID").Cohort.nunique().gt(1).any()
    for diet in DIETS:
        z=pd.read_csv(OUT/f"pred_{diet}.csv")
        pp=z[(z.label=="primary")&(z.fold!="all")]
        assert pp.fold.nunique()==12 and len(pp)==12
        assert len(z[z.label=="jack"])==60
        mx=pd.read_csv(OUT/f"matrix_{diet}.csv.gz")
        rows=p[p.Diet==diet]
        for r in pp.itertuples():
            train=rows[rows.Cohort!=r.fold]
            assert r.pairs==len(train) and r.mice==train.MouseID.nunique()
            test=rows[rows.Cohort==r.fold]
            assert set(train.MouseID).isdisjoint(test.MouseID)
            assert r.n_opportunities==r.k*len(test)
            mat=mx[mx.fold==r.fold].pivot(index="target",columns="source",values="BD_day")
            assert np.isclose(np.linalg.eigvals(mat).real.max(),r.rho,atol=1e-10)
        print(diet,"12 complete holdouts; matrix eigenvalues and sample counts verified")
