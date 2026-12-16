"""Independent small-system enumeration and archived numerical consistency checks."""
from pathlib import Path
import numpy as np
import pandas as pd

# All 166 nonconstant increasing binary functions on four labeled actions.
states=np.arange(16)
bits=1<<np.arange(4)
good=(states[:,None]&bits)>0
supersets=states[:,None]|bits
R=np.array([.4,.6,.8,1.3])
velocity=np.array([.1,-.3,-.2,.04])
def masses(z):
    x=np.exp(-z)
    return np.prod(np.where(good,1-x,x),axis=1)
count=0
for mask in range(1<<15,1<<16,2):
    win=(mask&(1<<states))!=0
    if np.any(win[:,None]&~win[supersets]):
        continue
    count+=1
    failure=~win
    def q(z):
        return masses(z)[failure].sum()
    decisive=win[supersets][failure].sum(axis=1)
    weights=masses(R)[failure]@win[supersets][failure]/q(R)
    step=1e-5
    numeric=(np.log(q(R+step*velocity))-np.log(q(R-step*velocity)))/(2*step)
    assert abs(numeric+weights@velocity)<2e-9
    misses=4-good[failure].sum(axis=1)
    d=misses.min()
    m=(misses==d).sum()
    for x in [1e-4,1e-7]:
        z=np.repeat(-np.log(x),4)
        K=masses(z)[failure]@decisive/q(z)
        assert abs(K-d)<20*x
        assert abs(q(z)/(m*x**d)-1)<20*x
assert count==166
D=Path(__file__).resolve().parent
def read(n):
    return pd.read_csv(D/(n+'.csv'))
v=read('cuts').query('remaining==0.5')
assert len(v)==48 and v.hit.sum()==47 and v.species.nunique()==7
assert v[v.hit==1].removed.median()==176 and v.smallest_found.median()==92
r=read('rescue').query('p==0.2')
assert (r.solo==0).sum()==14 and len(r)==47
assert (r.estimated_failure<=r.upper+1e-12).all()
assert (r.effective_count.dropna()>=r.loc[r.effective_count.notna(),'solo']-1e-10).all()
assert abs(r.estimated_failure.mean()-.223430)<1e-6
assert abs(r.upper.mean()-.505254)<1e-6
assert abs(r[r.solo==0].multi_rescue.mean()-.583429)<1e-6
g=read('graph_predictions').query('remaining==0.5')
assert np.allclose(g.groupby('model').brier.mean(),[.215095,.207518],atol=1e-6)
assert abs(g.reference_brier.mean()-.132706)<1e-6
b=read('monotone').set_index('model')
assert list(b.loc[['plant_all','plant_with_age','coral_pair','mouse_four'],'errors'])==[32,26,27,135]
f=read('run_forecasts').query('time==12 and duration==2')
a=f[f.system=='age_specific'].sort_values('group')
assert np.allclose(a.pred,[.670469,.445206],atol=1e-6)
assert list(a.dead)==[43,17]
w=read('delays')
assert (w[~w.strict].groupby('marker').n.sum()==8535).all()
assert abs(w[(~w.strict)&w.marker.eq('slow_age')].mae_delay.mean()-.043596)<1e-6
print('Passed all 166 nonconstant monotone rules, derivative and rare-event checks, and archived results.')

