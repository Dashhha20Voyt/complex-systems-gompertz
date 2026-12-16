from test import *
d=load();t=d[d.domain=='tree'].copy()
assert t.groupby(['cluster','year','dt']).window.nunique().max()==1
assert t.groupby('window').dt.nunique().max()==1
assert len(t)==25136 and t.y.sum()==2629
assert d[d.domain=='human'].y.sum()==235 and d[d.domain=='mouse'].id.nunique()==576
assert d.age.gt(0).all() and d.dt.gt(0).all()
s=pd.read_csv(O/'scores.csv');b=pd.read_csv(O/'bands.csv')
out=[]
for k in ['tree','mouse','human']:
 v=s[(s.tag=='main')&(s.domain==k)].set_index('model')
 g=b[(b.tag=='main')&(b.domain==k)&(b.model=='transfer')].sort_values('band')
 assert np.isclose(np.average(g.pred,weights=g.n),v.loc['transfer','pred'])
 out.append(dict(domain=k,calibration=bool(g.ratio.between(.8,1.25).all() and .8<=v.loc['transfer','ratio']<=1.25),beats_age=v.loc['transfer','logloss']<v.loc['age','logloss'],matches_local=v.loc['transfer','logloss']<=v.loc['local','logloss'],direction=np.sign(np.diff(g.pred.to_numpy()[::2])[0])==np.sign(np.diff(g.obs.to_numpy()[::2])[0])))
r=pd.DataFrame(out);print(r);r.to_csv(O/'criteria.csv',index=False)
assert not r.calibration.any() and not r.matches_local.any()
g=t[t.sp==65].copy();j=bands(g);g['external']=g.y*g.agent.isin([30,80])
a=pd.DataFrame(dict(n1=j==1,n3=j==3,y1=g.y*(j==1),y3=g.y*(j==3),f1=g.external*(j==1),f3=g.external*(j==3))).groupby(g.cluster).sum().to_numpy()
def frac(v):
 n,m,y,z,f,h=v.T
 return (f/n-h/m)/(y/n-z/m)
rng=np.random.default_rng(945)
q=np.concatenate([frac(a[rng.integers(len(a),size=(50,len(a)))].sum(1)) for _ in range(100)])
print('Share of observed difference, plot bootstrap percentiles',frac(a.sum(0)),np.quantile(q,[.025,.975]))
assert abs(frac(a.sum(0))-.96794)<1e-5
# Diamond example and exact failure probability for unit exponential shocks.
for t in np.linspace(0,.99,101):
 for sign in [-1,1]:
  c=min(1,2-sign*t)+min(2+sign*t,3)
  assert np.isclose(c,3+sign*t)
  assert np.isclose(np.exp(-c)/np.exp(-3),np.exp(-sign*t))
assert np.allclose(pd.read_csv(O/'paired.csv').eval('selection+missing+within-net'),0,atol=1e-10)
r=pd.read_csv(O/'channel_bands.csv')
assert np.allclose(r.pred,r.fire_land+r.biotic+r.other)
print('All checks passed')

