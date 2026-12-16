"""Verify the missing-data calculation against discrete enumeration."""
from itertools import product
import numpy as np
import pandas as pd
from check import OUT, forecast, observed, plants

def main():
    tested = 0
    for masks in product(range(1,8),repeat=3):
        labels = [[v for v in [1,2,4] if v&m] for m in masks]
        possibilities = []
        for outcomes in product(*labels):
            survivors = 3-outcomes.count(1)
            if survivors:
                possibilities.append(outcomes.count(2)/survivors-outcomes.count(1)/3)
        actual = observed(pd.DataFrame({"mask":masks}))
        expected = (min(possibilities),max(possibilities)) if possibilities else (np.nan,np.nan)
        assert np.allclose(actual,expected,equal_nan=True)
        tested += 1
    rng = np.random.default_rng(42)
    for _ in range(500):
        n = 3
        p = rng.dirichlet(np.ones(n))
        K,H = rng.dirichlet(np.ones(n+3),size=(2,n))
        lo,hi = forecast(p,K,H)
        def complete(kernel):
            all_states = rng.dirichlet(np.ones(n+1),size=n)
            live = rng.dirichlet(np.ones(n),size=n)
            next_states = kernel[:,:n]+live*kernel[:,n,None]+all_states[:,:n]*kernel[:,-1,None]
            death = kernel[:,-2]+all_states[:,-1]*kernel[:,-1]
            assert np.allclose(next_states.sum(1)+death,1)
            return next_states,death
        u,d = complete(K)
        _,d2 = complete(H)
        delta = (p@u@d2)/(p@u).sum()-p@d
        assert lo-1e-12<=delta<=hi+1e-12
        # With complete assessments, direct matrix propagation agrees exactly.
        def exact(u,d):
            return np.column_stack((u,np.zeros(n),d,np.zeros(n)))
        u2 = np.diag(1-d2)
        assert np.allclose(forecast(p,exact(u,d),exact(u2,d2)),(delta,delta))
    data = pd.read_csv(OUT/"results.csv")
    frame = plants()
    val = frame[(frame.arm=="V") & (frame.groups!="")]
    assert set(val.site).isdisjoint(frame.loc[frame.arm=="T","site"])
    assert (data.n==data.first_deaths+data.second_deaths+data.through_two+data.unresolved).all()
    print(f"{tested} exact outcome-mask tests, 500 probability-bound checks.")
    print(f"Plants: {len(val)} entries; {val.id.nunique()} distinct held-out plants; {val.site.nunique()} sites.")
    print("Development sites:",sorted(frame.loc[frame.arm=="T","site"].unique()))
    print("Validation sites:",sorted(val.site.unique()))

if __name__=="__main__":
    main()
