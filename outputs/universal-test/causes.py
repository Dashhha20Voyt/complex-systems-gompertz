from test import *
d=load();t=d[d.domain=='tree'].copy()
t['plotwindow']=t.cluster+'_'+t.year.astype(str)+'_'+t.dt.astype(str)
rows=[];matches=[];by=[];sensitivity=[]
def ci(g):
 a=g.assign(n1=g.band.eq(1).astype(int),n3=g.band.eq(3).astype(int),y1=g.y*g.band.eq(1),y3=g.y*g.band.eq(3)).groupby('cluster')[['n1','n3','y1','y3']].sum().to_numpy()
 rng=np.random.default_rng(42);v=[]
 for i in range(60):
  k=a[rng.integers(len(a),size=(50,len(a)))].sum(1)
  v.extend(k[:,3]/k[:,1]-k[:,2]/k[:,0])
 return np.quantile(v,[.025,.975])
for sp in [65,106,133]:
 g=t[t.sp==sp].copy();g['band']=bands(g)
 for j,u in g.groupby('band'):
  row=dict(sp=sp,band=j,n=len(u),risk=u.y.mean(),dia=u.dia.median())
  for k in range(10,81,10):row['c'+str(k)]=((u.y==1)&(u.agent==k)).mean()
  assert np.isclose(sum(row['c'+str(k)] for k in range(10,81,10)),row['risk'])
  rows.append(row)
 for k,u in g.groupby('group'):
  for j,v in u.groupby('band'):by.append(dict(sp=sp,group=k,band=j,n=len(v),y=v.y.mean()))
 for label,u in [('all',g),('omit80',g[g.agent.ne(80)|g.y.eq(0)]),('omit30_80',g[~g.agent.isin([30,80])|g.y.eq(0)])]:
  l,h=ci(u);a=u[u.band==1].y.mean();b=u[u.band==3].y.mean()
  sensitivity.append(dict(sp=sp,filter=label,young=a,old=b,diff=b-a,lo=l,hi=h))
 for label,key in [('plot','plotwindow'),('state','group')]:
  a=g.groupby([key,'band']).y.mean().unstack().dropna(subset=[1,3])
  v=(a[3]-a[1]).to_numpy();rng=np.random.default_rng(440)
  l,h=np.quantile(rng.choice(v,(5000,len(v))).mean(1),[.025,.975])
  matches.append(dict(sp=sp,match=label,n=len(a),young=a[1].mean(),old=a[3].mean(),diff=v.mean(),lo=l,hi=h))
for n,a in [('causes',rows),('matched',matches),('by_state',by),('sensitivity',sensitivity)]:
 r=pd.DataFrame(a);r.to_csv(O/(n+'.csv'),index=False);print(r.round(4).to_string(index=False))

