from atlas import *
t=pd.read_csv(O/'matrices.csv',low_memory=False)
b=t[t.named&t.primary].copy()
b['logdim']=np.log(b['dim'])
features=['logdim','density','loops','bidirectional','fecund_share']
g=b.groupby(['db','species','study'])[features+['delta']].mean().groupby(['db','species']).mean().reset_index()
families=b.groupby('species').Family.apply(lambda x:set(x.dropna()))
papers=b.groupby('species').study.apply(set)
assert all(families)
for i,x in g.iterrows():
 block=set(families.index[families.map(lambda v:bool(v&families[x.species]))])
 refs=set.union(*(papers[n] for n in block))
 block.update(papers.index[papers.map(lambda v:bool(v&refs))])
 tr=g[~g.species.isin(block)]
 y=tr.delta.to_numpy();a=tr[features].to_numpy();m=a.mean(0);s=a.std(0);z=(a-m)/s
 w=np.linalg.solve(z.T@z+10*np.eye(len(s)),z.T@(y-y.mean()))
 g.loc[i,['train','zero','mean','graph']]=[len(y),0,y.mean(),y.mean()+((x[features].to_numpy(float)-m)/s)@w]
g.to_csv(O/'heldout.csv',index=False)
for k,z in [('both',g),*g.groupby('db')]:
 for model in ['zero','mean','graph']:
  v=z[z.delta.abs()>1];print(k,model,len(z),round((z.delta-z[model]).abs().mean(),4),int((np.sign(v.delta)==np.sign(v[model])).sum()),len(v))
print(b[b.id.isin([249922,247375])][['species','pure_lo','pure_hi','id']])
print('multi',sum(b.starts>1),b[b.starts>1].species.nunique(),sum(b.groupby('species').size()>1))
print('threshold sensitivity',[(x,b[(b.pure_lo< -x)&(b.pure_hi>x)].species.nunique()) for x in [.1,1,2]])
print('animal/plants overlap',len(set(pd.read_csv(O/'forest.csv').species)&set(t.species)))
for k,idx in [('animal',249922),('plant',247375)]:
 d=read(k);i=np.flatnonzero(d['metadata'].MatrixID.astype(int).to_numpy()==idx)[0]
 c=d['matrixClass'][i];u=np.asarray(d['mat'][i]['matU'],float);u/=np.maximum(u.sum(0),1)
 j=(np.asarray(d['mat'][i]['matF'],float).sum(0)>0)&(c.MatrixClassOrganized.to_numpy()=='active')
 v=np.linalg.matrix_power(u,5);q=1-u.sum(0)
 e=pd.DataFrame(dict(stage=c.MatrixClassAuthor,q0=100*q,q5=100*((q@v)/v.sum(0)),eligible=j))
 e.to_csv(O/(str(idx)+'.csv'),index=False);print(e[j].head(10))

