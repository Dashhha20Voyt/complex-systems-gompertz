"""Independently recompute point predictions and audit main source counts."""
import pandas as pd,numpy as np,sys
from scipy.optimize import nnls
from pathlib import Path
O=Path(__file__).resolve().parent
D=Path(sys.argv[1])
def read(k):return pd.read_csv(O/(k+'.csv'))
p=read('physiology').query("variant=='main'")
m=read('mortality').query("method=='main'")
s=read('predictions').query("scenario=='main' and model=='held_out'").set_index('species')
g=read('errors').query("scenario=='main'").set_index('model')
x={}
y={}
for name in s.index:
    z=p[p.species==name].set_index('stage')
    w=m[m.species==name].set_index('stage')
    x[name]=np.log(z.at['young','challenge']*z.at['old','ordinary']/(z.at['old','challenge']*z.at['young','ordinary']))
    y[name]=np.log(w.at['old','h']/w.at['young','h'])
for target in x:
    train=sorted(set(x)-{target})
    q=nnls(np.array([[x[k]] for k in train]),np.array([y[k] for k in train]))[0][0]
    assert np.isclose(q,s.at[target,'q'])
    assert np.isclose(np.exp(q*x[target]),s.at[target,'predicted'])
assert np.isclose(np.prod(s.factor)**.2,g.at['held_out','geometric_factor'])
assert np.isclose(np.exp(np.mean(np.abs(list(y.values())))),g.at['constant','geometric_factor'])
t=pd.read_csv(D/'pine20.csv').query("sample=='main'")
assert t.groupby('old').size().tolist()==[4340,1172]
assert t.groupby('old').y.sum().tolist()==[686,92]
for old,k in [(False,'young'),(True,'old')]:
    a=t[t.old==old]
    h=m[(m.species=='pine')&(m.stage==k)].h.item()
    assert abs(np.sum(1-np.exp(-a.dt*h))-a.y.sum())<1.e-6
assert round(np.exp(y['dog']),3)==round(np.log(81/100)/np.log(157/163),3)
assert np.all(read('errors').query("model=='held_out' and scenario!='kingdom'").sort_values('scenario').geometric_factor.to_numpy()>read('errors').query("model=='constant'").sort_values('scenario').geometric_factor.to_numpy())
print('Independent point prediction and consistency checks passed.')

