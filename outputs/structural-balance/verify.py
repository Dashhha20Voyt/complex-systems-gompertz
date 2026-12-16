from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent
key = ['species','group']
s = pd.read_csv(OUT/'structure.csv.gz')
v = pd.read_csv(OUT/'validation.csv.gz')
r = pd.read_csv(OUT/'results.csv')
d = pd.read_csv(OUT/'dog-results.csv')
assert set(s.unit).isdisjoint(set(v.unit))
assert not s.duplicated(key+['unit','old']).any() and not v.duplicated(key+['unit','old']).any()
assert len(r)==37 and r.eligible.sum()==16
assert (r[r.eligible].direction_95=='undetermined').all()
assert (d.young+d.old).sum()==86 and d.eligible.all()
assert (d.cardiac_structure=='nonincreasing').all()
# Direct optimization over q00, q10, q01, q11 verifies the sharp bounds.
cone=np.array([[1,-1,0,0],[1,0,-1,0],[0,1,0,-1],[0,0,1,-1]])
for row in r.dropna(subset=['min_delta_q']).itertuples():
    g=s[s.species.eq(row.species)&s.group.eq(row.group)]
    delta=np.zeros(4)
    for age,part in g.groupby('old'):
        delta+=(2*age-1)*np.bincount(part.A+2*part.B,minlength=4)/len(part)
    for sign,edge in [(1,row.min_delta_q),(-1,row.max_delta_q)]:
        opt=linprog(sign*delta,A_ub=cone,b_ub=np.zeros(4),bounds=(0,1))
        assert opt.success and np.isclose(sign*opt.fun,edge)
for frame in [r[r.eligible],d]:
    for c in ['total','focal','rest']:
        assert (frame[c+'_min']<=frame[c+'_max']+1e-12).all()
        assert (frame[c+'_L95']<=frame[c+'_min']+1e-12).all()
        assert (frame[c+'_max']<=frame[c+'_U95']+1e-12).all()
a=r[(r.species=='Pinus ponderosa')&(r.group=='AZ/ordinary')].iloc[0]
assert np.isclose(a.delta_both,0) and np.isclose(a.v_over_u_at_zero,41/14)
assert np.isclose(a.total_min,0) and np.isclose(a.total_max,0)
assert not ((r[r.eligible].focal_max<0)&(r[r.eligible].rest_min>0)).any()
assert not ((d.focal_max<0)&(d.rest_min>0)).any()
print('Checked separate individuals/sites; upper-set criterion matches linear programming; endpoints and cited counts verified.')
