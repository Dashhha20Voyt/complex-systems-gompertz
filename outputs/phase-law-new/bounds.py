"""Sharp pointwise bounds over assignments of second-stage durations to entrants.

Both marginal samples have equal size. The feasible couplings are doubly
stochastic matrices; a linear functional attains each extremum at a permutation.
The calculation is retrospective and supplemental to the comparison in protocol.txt.
"""
from itertools import permutations
import numpy as np
import pandas as pd
from check import ROOT, sources, survival


def possible_survivors(x, v, t):
    a = np.sort(x)
    b = np.sort(v)
    n = len(a)
    assert n == len(b) and n > 0
    small, large = 0, n-1
    # Maximize the number of sums <= t. Discard a duration if not even
    # the earliest possible entry lets it finish by t.
    while small < n and large >= 0:
        if a[small]+b[large] <= t:
            small += 1
        large -= 1
    minimum_alive = n-small
    small, large = 0, n-1
    # Maximize the number of sums > t by the symmetric greedy assignment.
    while small < n and large >= 0:
        if a[large]+b[small] > t:
            large -= 1
        small += 1
    return minimum_alive, n-1-large


def verify():
    a = np.array([1., 1., 3., 5.])
    b = np.array([0., 1., 3., 3.])
    for t in range(10):
        hits = [np.count_nonzero(a+v > t) for v in permutations(b)]
        assert possible_survivors(a,b,t) == (min(hits),max(hits))


def run():
    verify()
    bounds = []
    for study,data,horizon in sources():
        days = np.arange(1,horizon+1)
        for block,test in data.groupby('block'):
            train = data[data.block != block]
            lower, upper = np.zeros(horizon), np.zeros(horizon)
            for env, group in test.groupby('env'):
                other = train[train.env == env]
                enter = other[other.switch.notna()]
                before = other[other.switch.isna()]
                x = enter.switch.to_numpy()
                v = (enter.end-enter.switch).to_numpy()
                unmatched = (before.end.to_numpy()[:,None]>days).sum(axis=0)
                low, high = np.array([possible_survivors(x,v,t) for t in days]).T
                original = survival(other.end,days)
                lo, hi = (low+unmatched)/len(other), (high+unmatched)/len(other)
                assert (lo <= original+1e-10).all() and (hi >= original-1e-10).all()
                lower += len(group)*lo/len(test)
                upper += len(group)*hi/len(test)
            bounds.append(pd.DataFrame(dict(study=study,block=block,day=days,low=lower,high=upper)))
    pd.concat(bounds,ignore_index=True).to_csv(ROOT/'bounds.csv',index=False)


if __name__ == '__main__':
    run()
