from prepare import *
d=pd.read_csv(P/'fia13.csv',dtype={'window':str})
rows=[];tests=[]
for label,states in [('old',train),('new',test)]:
 for sp,a,b in [(65,77,140),(106,64,117),(133,59,99)]:
  g=d[(d.sp==sp)&d.state.isin(states)].copy()
  g['band']=np.where(g.TOTAGE<=a,1,np.where(g.TOTAGE<=b,2,3))
  g['ext']=g.cause.isin([30,80]).astype(int);g['bio']=g.cause.isin([10,20]).astype(int)
  for j,u in g.groupby('band'):
   rows.append(dict(sample=label,sp=sp,band=j,n=len(u),events=u.y.sum(),risk=u.y.mean(),external=u.ext.mean(),biotic=u.bio.mean(),other=(u.y-u.ext-u.bio).mean(),dt=u.dt.mean()))
  if len(g)<100:continue
  # Plot-cluster bootstrap, resample separately in each state.
  v=pd.DataFrame({k+str(j):(g.band==j)*(1 if k=='n' else g[k]) for k in ['n','y','ext','bio'] for j in [1,3]})
  t=v.groupby([g.state,g['plot']]).sum()
  rng=np.random.default_rng(20261208);s=np.zeros((4000,8))
  for _,u in t.groupby(level=0):
   x=u.to_numpy()
   for i in range(0,len(s),50):s[i:i+50]+=x[rng.integers(len(x),size=(50,len(x)))].sum(1)
  def diff(x):
   n,m,y,z,f,h,u,v=x.T
   D=y/n-z/m;E=f/n-h/m;B=u/n-v/m
   return np.array([D,E,B,D-E,D-E-B])
  for k,z,val in zip(['all','external','biotic','non_external','other'],diff(s),diff(t.sum().to_numpy())):
   l,h=np.quantile(z,[.025,.975]);tests.append(dict(sample=label,sp=sp,measure=k,young_minus_old=val,low=l,high=h))
r=pd.DataFrame(rows);r.to_csv(O/'replication.csv',index=False)
v=pd.DataFrame(tests);v.to_csv(O/'replication_diff.csv',index=False)
print(r.round(5).to_string(index=False));print(v[v['sample']=='new'].round(5).to_string(index=False))

