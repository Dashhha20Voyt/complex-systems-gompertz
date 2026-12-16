from pathlib import Path
import numpy as np
import pandas as pd

r=Path(__file__).resolve().parent
h=pd.read_csv(r/'chimeras.csv')
assert (h.connected_both_died+h.disconnected_one_survived).sum()==15
assert (h.control_first_death_w==h.time_first_death_in_pair_w).all()
d=pd.read_csv(r/'calendar_bounds.csv').query('count_tol==0')
s=d[d.start.eq('1991-05-01') & d.older.eq('October')].iloc[0]
assert np.isclose(s.diff_lo,6/7-11/23) and np.isclose(s.diff_lo,s.diff_hi)
z=pd.read_csv(r/'matched_cells.csv').query("analysis=='primary'")
w=z.weight/z.weight.sum()
res=pd.read_csv(r/'matched_results.csv').iloc[0]
assert np.isclose((w*(z.old_risk-z.young_risk)).sum(),res.difference)
assert np.isclose(res.missing_diff_lo,(w*(z.old_lo-z.young_hi)).sum())
assert int(z.old_n.sum()+z.young_n.sum())==414 and len(z)==31
assert int(z.old_dead.sum()+z.young_dead.sum())==71 and res.unobserved==1
print("Verified matched risk, figure-based difference, and the 15 experimental fusions.")
