from net import *
def lump(net,tag):
 # Coarsest exact partition preserving the absorbing state.
 classes=np.zeros(len(net.live),int)
 for _ in range(len(classes)):
  C=np.eye(classes.max()+1)[classes].T
  key=np.column_stack([classes,np.round(net.k,12),np.round((C@net.Q).T,12)])
  _,c=np.unique(key,axis=0,return_inverse=True)
  if c.max()==classes.max():break
  classes=c
 else:raise AssertionError
 H=(C@net.Q)[:,[np.where(classes==j)[0][0] for j in range(len(C))]]
 assert np.max(abs(C@net.Q-H@C))<1e-10
 U=expm(H*.02)
 assert np.max(abs(C@expm(net.Q*.02)-U@C))<1e-10
 for j,row in enumerate(C):
  yield dict(graph=tag,stage=j,brokenMasks=str([x for x,w in zip(net.live,row) if w]),generatorColumn=str(H[:,j].tolist()),transitionColumn=str(U[:,j].tolist()))
def main():
 rows=[];summary=[]
 for tag,C in graphs():
  n=5 if tag=='shock' else 4
  a=Net(C,[1]*4+([.003] if n==5 else []),[49]*n)
  parts=list(lump(a,tag));rows.extend(parts)
  d=max(c.bit_count() for c in C);t=5/min(a.g);B=a.bound(1e6)[1]
  L=np.prod(1-a.p)-max(a.k)*(1+m.log(n))/min(a.g)
  c=L*(1-m.exp(-5))**(d-1)
  summary.append(dict(graph=tag,live=len(a.live),stages=len(parts),maxK=max(a.k),floor=c,deathCap=-m.expm1(-B*t),growthCap=1.1**2/c))
 save('stages.csv',rows);save('bulk.csv',summary);print(summary)
 # D has a direct edge 0 in parallel with a chain of three edges.
 C=minimal(lambda x:bool((x&1) and (x&14)),4)
 out=[]
 for label,u in [('baseline',[199]*4),('direct',[399,199,199,199]),('chain',[199,399,199,199])]:
  a=Net(C,[1]*4,u);t=5/min(a.g);B=a.bound(1e6)[1]
  L=np.prod(1-a.p)-max(a.k)*(1+m.log(4))/min(a.g)
  out.append(dict(target=label,lowerAfter=L*(1-m.exp(-5))*B,plateau=a.plateau,upper=B,k=max(a.k)))
 assert out[1]['upper']<out[2]['lowerAfter']
 save('intervention.csv',out);print(out)
if __name__=='__main__':main()

