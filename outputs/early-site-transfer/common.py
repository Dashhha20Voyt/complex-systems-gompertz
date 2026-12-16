from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]

def forecast(w,p,d):
    """Column j of p is the distribution at the next census given survival from j."""
    src=w>1e-12
    if not np.isfinite(d[src]).all():return np.nan
    q=d[src]@w[src]
    mass=w*(1-np.nan_to_num(d))
    use=mass>1e-12
    if q>=1-1e-12 or not np.isfinite(p[:,use]).all():return np.nan
    nxt=p[:,use]@mass[use]/(1-q)
    if abs(nxt.sum()-1)>1e-8:return np.nan
    dst=nxt>1e-12
    return d[dst]@nxt[dst]-q if np.isfinite(d[dst]).all() else np.nan

def direction(value,tol=.01):
    if not np.isfinite(value):return 'unknown'
    if value>tol+1e-10:return 'up'
    if value< -tol-1e-10:return 'down'
    return 'level'
