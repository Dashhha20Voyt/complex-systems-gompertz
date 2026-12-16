from test import *
# Exploratory after examining the cause decomposition. No use of follow-up covariates as predictors.
def competing(t,g,cols):
 x=t[cols].to_numpy(float);z=g[cols].to_numpy(float)
 mu=x.mean(0);mu[0]=0;sd=x.std(0);sd[sd==0]=1
 x=(x-mu)/sd;z=(z-mu)/sd
 y=t.y.to_numpy();dt=t.dt.to_numpy();c=np.eye(3)[t.cat]*(y[:,None])
 # Three constant competing intensities per interval. L2 penalty on non-intercepts.
 def fn(w):
  B=w.reshape(-1,3);v=x@B;r=np.exp(np.clip(v,-400,50));s=r.sum(1);h=dt*s;q=-np.expm1(-h)
  loss=np.where(y>0,-np.log(q)+np.log(s)-(c*v).sum(1),h)
  dh=np.where(y>0,1-h*np.exp(-h)/q,h)
  grad=x.T@(dh[:,None]*r/s[:,None]-c);grad[1:]+=B[1:]
  return (loss.sum()+.5*(B[1:]**2).sum())/len(x),grad.ravel()/len(x)
 w=np.zeros((len(cols),3));w[0,:]=-5
 res=minimize(fn,w.ravel(),jac=True,method='BFGS',options={'gtol':1e-8})
 assert np.linalg.norm(res.jac)<1e-5
 r=np.exp(z@res.x.reshape(-1,3));s=r.sum(1)
 return prob(s*g.dt.to_numpy())[:,None]*r/s[:,None]
def main():
 d=load();d=d[d.sp.isin([65,106,133])].copy()
 assert d[['elev','same','other','dead0','dia','age','x']].notna().all().all()
 d['cat']=np.select([d.agent.isin([30,80]),d.agent.isin([10,20])],[0,1],default=2)
 d['one']=1.;d['a']=np.log(d.age);d['diam']=np.log(d.dia)
 for k in ['same','other','dead0']:d[k]=np.log1p(d[k]/25)
 d['band']=d.groupby('sp').age.transform(lambda v:np.where(v<=v.quantile(1/3),1,np.where(v<=v.quantile(2/3),2,3)))
 summaries=[];cuts=[]
 for mode in ['region','species','both']:
  for sp,g in d.groupby('sp'):
   for model,feat in [('age',['one','a']),('body',['one','a','diam','x']),('site',['one','a','diam','x','elev']),('neighbors',['one','a','diam','x','elev','same','other','dead0']),('no_age',['one','diam','x','elev','same','other','dead0'])]:
    v=np.zeros((len(g),3))
    for k in g.group.unique():
     j=g.group.eq(k).to_numpy()
     if mode=='region':t=d[(d.sp==sp)&(d.group!=k)]
     elif mode=='species':t=d[(d.sp!=sp)&~d.cluster.isin(g.cluster)]
     else:t=d[(d.sp!=sp)&(d.group!=k)]
     assert set(t.cluster).isdisjoint(set(g.cluster[j]))
     v[j]=competing(t,g[j],feat)
    p=v.sum(1);y=g.y.to_numpy();l=-np.where(y==1,np.log(p),np.log1p(-p))
    for held in ['all',*g.group.unique()]:
     j=np.ones(len(g),bool) if held=='all' else g.group.eq(held).to_numpy()
     summaries.append(dict(mode=mode,sp=sp,model=model,held=held,n=j.sum(),obs=y[j].mean(),pred=p[j].mean(),loss=l[j].mean()))
    for b in [1,2,3]:
     j=g.band.eq(b).to_numpy()
     cuts.append(dict(mode=mode,sp=sp,model=model,band=b,obs=y[j].mean(),pred=p[j].mean(),fire_land=v[j,0].mean(),biotic=v[j,1].mean(),other=v[j,2].mean()))
 s=pd.DataFrame(summaries);s.to_csv(O/'channel_scores.csv',index=False)
 c=pd.DataFrame(cuts);c.to_csv(O/'channel_bands.csv',index=False)
 print(s[s.held=='all'].pivot(index=['mode','sp'],columns='model',values='loss').round(5))
 print(c[(c.model=='neighbors')&(c.band!=2)].round(4).to_string(index=False))
if __name__=='__main__':main()

