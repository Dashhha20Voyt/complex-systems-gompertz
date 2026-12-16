from prepare import *
from scipy.optimize import minimize
def fit(t,g,feature):
 cols=['a','d','CR','ELEV'];x=t[cols].to_numpy(float);z=g[cols].to_numpy(float)
 mu=x.mean(0);sd=x.std(0);assert sd.min()>0
 x=np.column_stack([np.ones(len(t)),(x-mu)/sd]);z=np.column_stack([np.ones(len(g)),(z-mu)/sd])
 y=t.y.to_numpy();dt=t.dt.to_numpy();c=np.eye(3)[t.cat]*(y[:,None])
 f='stem' if feature=='free' else feature
 u=t[f].to_numpy(float) if f!='base' else np.zeros(len(t))
 mu=u.mean();sd=u.std() or 1;u=(u-mu)/sd
 v=(g[f].to_numpy(float)-mu)/sd if f!='base' else np.zeros(len(g))
 def fn(w):
  B=w[:-1].reshape(-1,3);r0=x@B;r0[:,0]+=u*w[-1]
  r=np.exp(np.clip(r0,-400,50));s=r.sum(1);h=dt*s;q=-np.expm1(-h)
  loss=np.where(y>0,-np.log(q)+np.log(s)-(c*r0).sum(1),h)
  dh=np.where(y>0,1-h*np.exp(-h)/q,h)
  grad=dh[:,None]*r/s[:,None]-c
  J=x.T@grad;J[1:]+=B[1:]
  return (loss.sum()+.5*((B[1:]**2).sum()+w[-1]**2))/len(x),np.r_[J.ravel(),u@grad[:,0]+w[-1]]/len(x)
 w=np.zeros(16);w[:3]=-5
 upper=0 if feature in ['stem','weak'] else None
 r=minimize(fn,w,jac=True,method='L-BFGS-B',bounds=[(None,None)]*15+[(None,upper)],options={'gtol':1e-10,'ftol':1e-14,'maxiter':600})
 assert r.success,r.message
 grad=r.jac.copy()
 if upper==0 and r.x[-1]>=-1e-9:grad[-1]=max(0,grad[-1])
 assert abs(grad).max()<2e-6
 a=z@r.x[:-1].reshape(-1,3);a[:,0]+=v*r.x[-1];rates=np.exp(a)
 h=rates.sum(1)*g.dt.to_numpy();p=-np.expm1(-h)
 cprob=p[:,None]*rates/rates.sum(1)[:,None]
 assert np.allclose(cprob.sum(1),p)
 loss=np.where(g.y==1,-np.log(cprob[np.arange(len(g)),g.cat]),h)
 binary=np.where(g.y==1,-np.log(p),h)
 return pd.DataFrame(dict(pred=p,chan=cprob[:,0],loss=loss,binary=binary,coef=r.x[-1]/sd,train=len(t)),index=g.index)
def boot(g):
 # Fixed fitted rules, resampling test plots separately by state.
 a=g.assign(n=1).groupby(['state','plot'])[['gain','gain2','n']].sum()
 r=np.random.default_rng(42);s=np.zeros((3000,3))
 for _,f in a.groupby(level=0):
  x=f.to_numpy()
  for i in range(0,len(s),50):s[i:i+50]+=x[r.integers(len(x),size=(50,len(x)))].sum(1)
 return np.quantile(s[:,:2]/s[:,2:], [.025,.975],axis=0).T.flatten()
def evaluate():
 d=pd.read_csv(P/'fia13.csv');d['a']=np.log(d.TOTAGE);d['d']=np.log(d.DIA);d['weak']=np.minimum(d.stem,d.root);d['juniper']=d.species.str.startswith('Juniperus').astype(int)
 details=[];scores=[];cuts=[];states=[]
 for task in ['main','insects_disease','paired']:
  a=d.dropna(subset=['root']).copy() if task=='paired' else d.copy()
  a['cat']=np.select([a.cause.isin([10,20] if task=='insects_disease' else [10,20,50]),a.cause.isin([30,80])],[0,1],default=2)
  a['ev']=a.cat.eq(0).astype(int);t=a[a.state.isin(train)];g=a[a.state.isin(test)].copy()
  assert set(g['plot']).isdisjoint(set(t['plot']))
  g['band']=g.groupby('sp').TOTAGE.transform(lambda v:np.where(v<=v.quantile(1/3),1,np.where(v<=v.quantile(2/3),2,3)))
  for mode in ['new_state','new_both']:
   for feature in ['base','stem','free','juniper']+(['weak'] if task=='paired' else []):
    f=pd.concat([fit(t[t.sp!=k] if mode=='new_both' else t,b,feature) for k,b in g.groupby('sp')])
    v=g.join(f);assert v.pred.notna().all()
    if feature=='base':ref=v.copy()
    v['gain']=ref.loss-v.loss;v['gain2']=ref.binary-v.binary
    meta=dict(task=task,mode=mode,model=feature)
    def row(u):
     return dict(**meta,n=len(u),events=u.y.sum(),obs=u.y.mean(),pred=u.pred.mean(),ratio=u.pred.sum()/u.y.sum() if u.y.sum() else np.nan,channel=u.ev.mean(),chan_pred=u.chan.mean(),loss=u.loss.mean(),binary=u.binary.mean(),gain=u.gain.mean(),gain2=u.gain2.mean())
    b=boot(v) if feature!='base' else np.zeros(4)
    scores.append(dict(**row(v),plots=v['plot'].nunique(),species=v.sp.nunique(),macro=v.groupby('sp').gain.mean().mean(),lo=b[0],hi=b[1],lo2=b[2],hi2=b[3]))
    for k,u in v.groupby('species'):
     details.append(dict(**row(u),species_name=k,coef=u.coef.iloc[0],training=u.train.iloc[0]))
     for j,q in u.groupby('band'):cuts.append(dict(**row(q),species_name=k,band=j,age0=q.TOTAGE.min(),age1=q.TOTAGE.max(),dt=q.dt.mean()))
    for k,u in v.groupby('state'):states.append(dict(**row(u),state=k))
 for n,a in [('scores',scores),('species',details),('bands',cuts),('states',states)]:pd.DataFrame(a).to_csv(O/(n+'.csv'),index=False)
 print(pd.DataFrame(scores).query("mode=='new_both'")[['task','model','n','species','obs','pred','loss','gain','lo','hi','gain2','macro']].round(6).to_string(index=False))
if __name__=='__main__':evaluate()

