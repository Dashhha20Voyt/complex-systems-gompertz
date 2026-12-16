from leaf_data import *
X=np.vstack(train);Y=np.concatenate(target);names=np.asarray(names)
def fit(x,y):
    mu=x.mean(0);sd=x.std(0);sd[sd==0]=1
    x=np.ascontiguousarray(np.column_stack([np.ones(len(x)),(x-mu)/sd]))
    def obj(b):
        t=np.einsum('ij,j->i',x,b)
        return np.logaddexp(0,t).sum()-y.dot(t)+.5*b[1:]@b[1:],np.einsum('ij,i->j',x,expit(t)-y)+np.r_[0,b[1:]]
    f=minimize(obj,np.zeros(x.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-11})
    assert f.success
    b=f.x[1:]/sd
    return np.r_[f.x[0]-mu@b,b]
N=160;out=[];pars=[]
for sp in sorted(set(names)):
    print(sp,flush=True)
    for model,nf in [('global',7),('neighbors',8)]:
        beta=fit(X[names!=sp,:nf],Y[names!=sp]);pars.append(dict(excluded=sp,model=model,**dict(zip(['intercept','width','degree','stress','stress2','span','step','damaged','local'],beta))))
        for idx,(name,(A,d,W,lo,hi,times)) in enumerate(leaves.items()):
            if not name.startswith(sp+'_'):continue
            rng=np.random.default_rng(907+idx)
            z=np.zeros((N,len(d)),bool);L0=largest(A,~z[0])
            for k in range(10):
                h=features(z,A,d,W,lo,hi,k)
                p=expit(beta[0]+sum(b*x for b,x in zip(beta[1:],h)))
                z|=rng.random(z.shape)<p
                obs=largest(A,~(times<=k+1))/L0
                sim=np.array([largest(A,~row) for row in z])/L0
                for level in [.25,.5,.75]:
                    out.append(dict(species=sp,leaf=name,model=model,step=k+1,stress=lo+(hi-lo)*(k+1)/10,initial_component=L0,remaining=level,actual_fraction=obs,actual=int(obs<=level),pred=np.mean(sim<=level),simulations=N))
pd.DataFrame(out).to_csv(D/'connectivity.csv',index=False)
pd.DataFrame(pars).to_csv(D/'connectivity_rates.csv',index=False)

