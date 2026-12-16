"""Numerical checks of signs, the order bounds and the independent forest forecasts."""
import itertools, math, sys
from pathlib import Path
import numpy as np
import pandas as pd
from fetch import HERE, TRAIN
from predict import edges

def mechanics():
    # Two parallel links followed by one mandatory link.
    capacities = np.array([3.,2.,8.])
    loss = np.array([.04,.015,.006])
    alpha = 1.8
    for t in np.linspace(0,20,101):
        def hazard(s):
            c = capacities*np.exp(-loss*s)
            return min(c[0]+c[1],c[2])**(-alpha)
        c = capacities*np.exp(-loss*t)
        expected = alpha*np.dot(loss[:2],c[:2])/sum(c[:2])
        step = 1e-4
        observed = (np.log(hazard(t+step))-np.log(hazard(t-step)))/(2*step)
        assert abs(observed-expected)<1e-9
    for gamma in [.6,1,1.8]:
        for t in np.linspace(0,3,101):
            a,c0 = .02,4.
            c = c0*np.exp(-a*t) if gamma==1 else (c0**(1-gamma)+(gamma-1)*a*t)**(1/(1-gamma))
            h = (c0/c)**alpha
            exact = np.exp(alpha*a*t) if gamma==1 else (1+(gamma-1)*a*c0**(gamma-1)*t)**(alpha/(gamma-1))
            assert abs(h-exact)<1e-11
    # Every monotone risk vector is a mixture of threshold vectors and constants.
    rng = np.random.default_rng(411)
    for n in range(2,15):
        for _ in range(100):
            gap = rng.dirichlet(np.ones(n))-rng.dirichlet(np.ones(n))
            basis = np.r_[0,np.cumsum(gap)]
            risk = np.sort(rng.random(n))[::-1]
            weights = np.r_[1-risk[0],-np.diff(risk),risk[-1]]
            assert abs(gap@risk-basis@weights)<1e-11
            assert min(basis)-1e-12<=gap@risk<=max(basis)+1e-12

def audit(folder):
    t = pd.read_csv(folder/'reserve16.csv')
    r = pd.read_csv(HERE/'replication.csv').query("window=='shared'")
    coef = pd.read_csv(HERE/'replication_coefficients.csv').query("window=='shared' and model=='environment'").iloc[0]
    train = t[t.state.isin(TRAIN)&~t.species.isin(r.species)]
    assert len(train)==coef.n_train
    assert len(r)==9 and r.n.sum()==4154
    for row in r.itertuples():
        g = t[(t.state=='MT')&(t.species==row.species)]
        side = edges(g)[0]
        intensity = math.exp(coef.intercept)*g.DIA**coef.log_diameter*np.exp(
            coef.crown*g.CR/100+coef.standing*g.standing)
        q = 1-np.exp(-g.dt*intensity)
        assert abs(q.mean()-row.environment_risk)<1e-10
        assert abs(100*(q[side==1].mean()-q[side==-1].mean())-row.environment_delta)<1e-9
    bounds = pd.read_csv(HERE/'bounds.csv')
    assert (bounds.lower<=bounds.rank_shift+1e-8).all() and (bounds.upper>=bounds.rank_shift-1e-8).all()
    for prefix in ['','shared_']:
        parts = pd.read_csv(HERE/(prefix+'contributions.csv'))
        assert np.allclose(parts[['diameter','crown','standing','duration']].sum(axis=1),parts.predicted)
    print('Checks passed. Independent forecast reconstruction, decomposition and mathematical examples.')

if __name__ == '__main__':
    mechanics()
    audit(Path(sys.argv[1]))

