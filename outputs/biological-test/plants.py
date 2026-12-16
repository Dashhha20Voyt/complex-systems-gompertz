from base import *
ids=[205,207,208,209]
# Cache only the filtered demographic outputs, no Pladias raw records in distribution.
z=pd.read_csv(O/'demography.csv')
traits={i:trait(i) for i in ids}
scores=[];preds=[]
for t in [5,1,10]:
 d=z[z.t==t];z1=d.groupby(['species','study']).delta.median().groupby('species').median().to_frame()
 z1['family']=d.groupby('species').family.first()
 z1['refs']=d.groupby('species').study.agg(set)
 z1['form']=d.groupby('species').form.first()
 for i in ids:z1[str(i)]=z1.index.map(traits[i])
 g=z1.dropna().copy()
 print(t,len(z1),len(g),g.form.value_counts().to_dict(),len(set.union(*g.refs)))
 X=np.log1p(g[list(map(str,ids))].to_numpy());y=g.delta.to_numpy()
 for penalty,drop in [(1,False),(1,True),(.1,False),(10,False)]:
  if t!=5 and (drop or penalty!=1):continue
  rows=[]
  for fam in sorted(set(g.family)):
   test=(g.family==fam).to_numpy();train=~test
   if drop:train&=g.refs.map(set.union(*g.refs[test]).isdisjoint).to_numpy()
   assert train.sum()>1
   sd=X[train].std(0);Z=(X-X[train].mean(0))/np.where(sd>0,sd,1)
   a=Z[train];b=y[train];mu=b.mean()
   w=np.linalg.solve(a.T@a+penalty*np.eye(len(ids)),a.T@(b-mu))
   for j in np.flatnonzero(test):
    rows.append(dict(t=t,penalty=penalty,drop=drop,species=g.index[j],family=fam,y=y[j],mean=mu,median=np.median(b),fit=mu+Z[j]@w,train=train.sum()))
  preds+=rows;r=pd.DataFrame(rows);assert len(r)==len(g)
  e=abs(r.y-r['mean']);f=abs(r.y-r.fit);r['gain']=e-f
  a=r.groupby('family').gain.agg(['sum','size']).to_numpy();k=np.random.default_rng(108).integers(len(a),size=(20000,len(a)));v=a[k].sum(1)
  lo,hi=np.quantile(v[:,0]/v[:,1],[.025,.975])
  scores.append(dict(t=t,penalty=penalty,drop=drop,n=len(g),families=len(a),base=e.mean(),median=abs(r.y-r['median']).mean(),zero=abs(r.y).mean(),fit=f.mean(),gain=r.gain.mean(),low=lo,high=hi,better=sum(e>f),family_gain=np.mean(a[:,0]/a[:,1])))
pd.DataFrame(preds).to_csv(O/'predictions.csv',index=False)
s=pd.DataFrame(scores);s.to_csv(O/'scores.csv',index=False);print(s.round(3).to_string(index=False))

