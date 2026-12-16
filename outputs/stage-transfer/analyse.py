from extract import *
z=pd.read_csv(O/'matrices.csv')
bud,depth=trait(205),trait(206)
tables=[];preds=[];scores=[]
def risk_table(a,tag,eps=1):
 for db,m in a.groupby('db'):
  f=m[m.n>=2];r=f[(f.lo < -eps)&(f.hi > eps)];pure=f[(f.pureLo < -eps)&(f.pureHi > eps)]
  tables.append(dict(tag=tag,db=db,N=len(m),species=m.species.nunique(),multi=len(f),multiSpecies=f.species.nunique(),both=len(r),pure=len(pure),anySpecies=r.species.nunique(),down=int((f.hi < -eps).sum()),up=int((f.lo>eps).sum()),flat=int(((f.lo>=-eps)&(f.hi<=eps)).sum()),medianFraction=f.assign(change=(f.lo < -eps)&(f.hi > eps)).groupby('species').change.mean().mean()))
def species(m):
 g=m[m.db=='plant'].copy()
 assert g.groupby('species').family.nunique().max()==1
 cols=['q0','delta','first']
 v=g.groupby(['species','study'])[cols].median().groupby('species').median()
 v['family']=g.groupby('species').family.first()
 v['form']=g.groupby('species').form.agg(lambda x:x.mode().iloc[0])
 v['refs']=g.groupby('species').study.agg(set)
 v['bud']=v.index.map(bud);v['depth']=v.index.map(depth)
 return v
def fit(g,target,feats,drop):
 y=g[target].to_numpy();b=pd.get_dummies(g.form,dtype=float).to_numpy()
 f=g.family.to_numpy();out=np.zeros(len(y));coef=np.full(len(y),np.nan)
 for fam in sorted(set(f)):
  test=f==fam;train=~test
  if drop:
   refs=set.union(*g.refs[test]);train&=g.refs.map(refs.isdisjoint).to_numpy()
  X=b.copy() if 'form' in feats else np.empty((len(g),0))
  for col in ['bud','depth']:
   if col in feats:
    a=np.log1p(g[col].to_numpy(float));sd=a[train].std()
    X=np.column_stack([X,(a-a[train].mean())/(sd or 1)])
  X=np.column_stack([np.ones(len(g)),X]);A=X[train]
  w=np.linalg.solve(A.T@A+np.diag([0]+[1]*(X.shape[1]-1)),A.T@y[train])
  out[test]=X[test]@w
  if 'bud' in feats:coef[test]=w[-1]
 return out,coef
def compare(g,tag,base='form',full='form+bud',target='delta',drop=False):
 for col in ['bud','depth']:
  if col in full:g=g[g[col].notna()]
 y=g[target].to_numpy();a,_=fit(g,target,base,drop);b,w=fit(g,target,full,drop)
 e=np.abs(a-y);h=np.abs(b-y)
 t=pd.DataFrame(dict(tag=tag,species=g.index,family=g.family,form=g.form,y=y,base=a,full=b,gain=e-h,lastCoef=w))
 preds.append(t);f=t.groupby('family').gain.agg(['sum','size'])
 k=rng.integers(len(f),size=(10000,len(f)));boot=f['sum'].to_numpy()[k].sum(1)/f['size'].to_numpy()[k].sum(1)
 l,u=np.quantile(boot,[.025,.975])
 scores.append(dict(tag=tag,n=len(g),families=len(f),studies=len(set.union(*g.refs)),trees=sum(g.form=='Tree'),base=base,full=full,target=target,mae0=e.mean(),mae1=h.mean(),gain=(e-h).mean(),low=l,high=u,medCoef=np.median(w),zero=np.mean(abs(y)),rmse0=np.mean((a-y)**2)**.5,rmse1=np.mean((b-y)**2)**.5))
m=z[(z.kind=='Individual')&(z.t==5)]
risk_table(m,'main');risk_table(m,'eps0.1',.1);risk_table(m,'eps2',2);risk_table(m[m.form=='Tree'],'trees')
g=species(m)
g.drop(columns=['refs','bud','depth']).assign(hasBud=g.bud.notna(),hasDepth=g.depth.notna()).to_csv(O/'species.csv')
compare(g,'forms','mean','form');compare(g,'buds');compare(g,'paper',drop=True);compare(g,'q0',target='q0');compare(g,'first',target='first')
compare(g,'depth','form+bud','form+bud+depth')
for tag,a in [('year1',z[(z.kind=='Individual')&(z.t==1)]),('year10',z[(z.kind=='Individual')&(z.t==10)]),('strict',m[m.excess<1e-12]),('survive',m[m.minS>=.01]),('mean',z[(z.kind=='Mean')&(z.t==5)]),('multiple',m[m.n>=2])]:
 risk_table(a,tag);compare(species(a),tag)
for name,df in [('bounds',pd.DataFrame(tables)),('scores',pd.DataFrame(scores)),('predictions',pd.concat(preds))]:
 df.to_csv(O/(name+'.csv'),index=False)
 if name!='predictions':print(df.round(4).to_string(index=False))

