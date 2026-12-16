"""Within-step shared Gaussian stresses. Pair moments calibrated only on other species."""
from leaf_data import *
from scipy.special import ndtri
from scipy.sparse import eye,diags,triu
from numpy.polynomial.legendre import leggauss
R=pd.read_csv(D/'connectivity_rates.csv')
nodes,weights=leggauss(16)
def both(p,q,r):
    # Integrate the derivative of the bivariate normal CDF in the correlation.
    x=ndtri(np.clip(p,1e-14,1-1e-14));y=ndtri(np.clip(q,1e-14,1-1e-14))
    ans=p*q
    for v,w in zip(nodes,weights):
        t=r*(v+1)/2;u=1-t*t
        ans=ans+w*r/(4*np.pi*np.sqrt(u))*np.exp(-(x*x-2*t*x*y+y*y)/(2*u))
    return ans
def matrix(A,d):
    B=eye(len(d))+diags(1/np.sqrt(np.maximum(d,1)))@A
    return (diags(1/np.sqrt(1+(d>0).astype(float)))@B).tocsr()
def probability(z,A,d,W,lo,hi,k,b):
    f=features(z,A,d,W,lo,hi,k)
    return expit(b[0]+sum(c*x for c,x in zip(b[1:],f)))
def moments(leaf,beta):
    A,d,W,lo,hi,t=leaf;B=matrix(A,d)
    i,j=triu(A,1).nonzero();rho=np.asarray(B[i].multiply(B[j]).sum(axis=1)).ravel()
    sums=np.zeros(4)
    for k in range(10):
        z=t<=k;y=t==k+1;at=~(z[i]|z[j])
        p=probability(z[None,:],A,d,W,lo,hi,k,beta)[0]
        u,v=p[i[at]],p[j[at]]
        sums+=np.array([at.sum(),(y[i[at]]&y[j[at]]).sum(),(u*v).sum(),both(u,v,rho[at]).sum()])
    return sums
N=240;out=[];pars=[];mom=[]
for sp in sorted(set(names)):
    print(sp,flush=True)
    b=R[(R.excluded==sp)&(R.model=='neighbors')].iloc[0,2:].to_numpy(float)
    tr=sum((moments(h,b) for name,h in leaves.items() if not name.startswith(sp+'_')))
    raw=(tr[1]-tr[2])/(tr[3]-tr[2]);alpha=np.clip(raw,0,1)
    pars.append(dict(excluded=sp,raw=raw,alpha=alpha,train_pairs=tr[0],train_joint=tr[1],train_ind=tr[2],train_full=tr[3]))
    for idx,(name,(A,d,W,lo,hi,t)) in enumerate(leaves.items()):
        if not name.startswith(sp+'_'):continue
        n,o,p,q=moments(leaves[name],b)
        mom.append(dict(species=sp,leaf=name,exposed=n,obs=o,ind=p,shared=p+alpha*(q-p)))
        B=matrix(A,d)
        for mode in ['ind','shared']:
            rng=np.random.default_rng(7441+idx)
            z=np.zeros((N,len(d)),bool);L0=largest(A,~z[0])
            for k in range(10):
                prob=probability(z,A,d,W,lo,hi,k,b)
                noise=rng.normal(size=z.shape);use=rng.random(N)<alpha
                if mode=='shared':noise[use]=(B@noise[use].T).T
                z|=noise<ndtri(prob)
                obs=largest(A,~(t<=k+1))/L0
                sim=np.array([largest(A,~row) for row in z])/L0
                for level in [.25,.5,.75]:
                    event=sim<=level
                    out.append(dict(species=sp,leaf=name,model=mode,step=k+1,remaining=level,actual=int(obs<=level),pred=event.mean(),first=event[:N//2].mean(),second=event[N//2:].mean(),simulations=N))
    for fn,rows in [('sync',out),('sync_rates',pars),('sync_pairs',mom)]:pd.DataFrame(rows).to_csv(D/(fn+'.csv'),index=False)

