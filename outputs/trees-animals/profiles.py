from cross import O,P,np,pd
from scipy.optimize import minimize
from scipy.special import exprel
from scipy.stats import t as student
results=[];profiles=[]
def fit(name,t,u,y,n,cluster,continuous=False,edges=None):
 t,u,y,n=[np.asarray(z,float) for z in [t,u,y,n]]
 dt=u-t;assert min(dt)>=0 and min(t)>0
 ref=np.median(u);scale=max(u)-min(t)
 if continuous:
  for a,b in zip(edges,edges[1:]):
   time=np.maximum(0,np.minimum(u,b)-np.maximum(t,a)).sum()
   deaths=y[(u>=a)&(u<b)].sum()
   profiles.append(dict(name=name,age0=a,age1=b,events=deaths,exposure=time,h=deaths/time,n=(u>=a).sum()))
 else:
  j=np.searchsorted(edges,t,side='right')
  for k in np.unique(j):
   z=j==k;q=y[z].sum()/n[z].sum()
   profiles.append(dict(name=name,age0=min(t[z]),age1=max(t[z]),events=y[z].sum(),exposure=np.average(dt[z],weights=n[z]),h=-np.log1p(-q)/np.average(dt[z],weights=n[z]),n=n[z].sum(),q=q))
 for model in ['constant','exponential','weibull']:
  def logs(theta):
   A=np.exp(theta[0]);b=theta[1] if len(theta)>1 else 0
   if model=='weibull':
    k=np.exp(b);r=np.log(u/t)
    H=A*t*(t/ref)**(k-1)*r*exprel(k*r);logh=theta[0]+(k-1)*np.log(u/ref)
   else:
    beta=b/scale;H=A*np.exp(beta*(t-ref))*dt*exprel(beta*dt);logh=theta[0]+beta*(u-ref)
   if continuous:return y*logh-H
   return y*np.log(-np.expm1(-H))-(n-y)*H
  f=lambda x:-logs(x).sum()
  z=[np.log(y.sum()/(n@dt))]+([] if model=='constant' else [0.])
  opt=minimize(f,z,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-8,'maxiter':1200});assert opt.success
  x=opt.x;low=high=beta=k=np.nan
  if model=='weibull':k=np.exp(x[1])
  if model=='exponential':
   h=1e-4;E=np.eye(2)*h;score=np.stack([(logs(x+e)-logs(x-e))/(2*h) for e in E],1)
   H=np.array([[(f(x+a+b)-f(x+a-b)-f(x-a+b)+f(x-a-b))/(4*h*h) for b in E] for a in E])
   J=np.linalg.inv(H)
   if cluster is None:cov=J;crit=1.96
   else:
    S=pd.DataFrame(score).groupby(np.asarray(cluster)).sum().to_numpy();m=len(S)
    cov=J@(S.T@S)@J*m/(m-1);crit=student.ppf(.975,m-1)
   beta=x[1]/scale;w=crit*np.sqrt(cov[1,1])/scale;low=beta-w;high=beta+w
  results.append(dict(name=name,model=model,age0=t.min(),age1=u.max(),ref=ref,rate=np.exp(x[0]),beta=beta,low=low,high=high,k=k,negative_loglik=opt.fun,events=y.sum()))
d=pd.read_csv(P/'analysis12.csv',low_memory=False)
d=d[d['first']].copy()
for name,g,edges in [('juniper',d[d.sp==65],[78,141]),('pine',d[d.sp==106],[65,118]),('mouse',d[d.domain=='mouse'],[1.59,2.014]),('human',d[d.domain=='human'],[52,63])]:
 fit(name,g.age,g.age+g.dt,g.y,np.ones(len(g)),g.cluster,edges=edges)
g=pd.read_csv(O/'uk_counts.csv');g=g[(g.table=='all')&g.age.between(3,14)]
fit('dog',g.age,g.age+1,g.dead,g.alive,None,edges=np.arange(4,15))
for name,i,start in [('naked',4,183),('damara',6,270)]:
 g=pd.read_csv(P/f'nmr{i}.csv');g=g[g.days>=start];t=start/365.25
 fit(name,np.full(len(g),t),g.days/365.25,g.death,np.ones(len(g)),None,True,[t,2,5,10,15,21,36] if i==4 else [t,2,5,10,15,21])
 if i==4:
  for age in [2,5]:
   a=g[g.days>=age*365.25]
   fit(name+str(age),np.full(len(a),age),a.days/365.25,a.death,np.ones(len(a)),None,True,[age,10,15,21,36])
r=pd.DataFrame(results);r.to_csv(O/'profiles.csv',index=False);pd.DataFrame(profiles).to_csv(O/'observed.csv',index=False)
print(r[r.model=='exponential'][['name','beta','low','high','events']].round(5));print(r.pivot(index='name',columns='model',values='negative_loglik').round(3))

