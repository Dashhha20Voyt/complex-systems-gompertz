"""Reproduce the supplied simulation and check observed versus latent hazards."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

OUT = Path(__file__).resolve().parent
rng = np.random.default_rng(123)
n, dt = 50000, .05
x, u = np.zeros(n), np.zeros(n)
alive = np.ones(n, dtype=bool)
rows = []
for step in range(100):
    t = step*dt
    in_bin = alive & (x >= 1.8) & (x <= 2.2)
    hazard = .3*np.maximum(x,0) + .4*np.maximum(u,0)
    died = alive & (rng.random(n) < -np.expm1(-hazard*dt))
    if step in (30,70):
        size = in_bin.sum()
        deaths = (died & in_bin).sum()
        q = deaths/size
        bounds = [beta_dist.ppf(.025,deaths,size-deaths+1) if deaths else 0,
                  beta_dist.ppf(.975,deaths+1,size-deaths) if deaths<size else 1]
        rows.append(dict(time=t, at_risk=size, deaths=deaths,
            printed_residual=(.4*u[in_bin]).mean(), true_hidden_hazard=.4*np.maximum(u[in_bin],0).mean(),
            true_total_hazard=hazard[in_bin].mean(), observed_rate=-np.log1p(-q)/dt,
            observed_lo=-np.log1p(-bounds[0])/dt, observed_hi=-np.log1p(-bounds[1])/dt))
    alive[died] = False
    x += dt + .5*np.sqrt(dt)*rng.standard_normal(n)
    u += .8*dt + .4*np.sqrt(dt)*rng.standard_normal(n)
pd.DataFrame(rows).to_csv(OUT/"simulation-check.csv",index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
