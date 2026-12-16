"""Forward killed chain and independent event simulation for one growing pool."""
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from dynamics import D,feedback,fluid

def forward(j,M0=8,cap=40,T=4.):
    # State (population, damaged, charged). Absorption at death or first overflow.
    keys=[(m,i,r) for m in range(M0,cap+1) for i in range(m+1) for r in range(m+1)]
    idx={key:i for i,key in enumerate(keys)}
    dead=len(keys);overflow=dead+1
    rows=[];cols=[];rates=[]
    for src,(m,i,r) in enumerate(keys):
        x=i/m
        changes=[
            ((m,i+1,r),(m-i)*(.04+.65*x+.4*x*x)),
            ((m,i-1,r),.05*i),
            ((m,i-1,r-1),i*r/m),
            ((m,i,r+1),(m-r)*(.1+j*x)),
            ((m,i,r-1),.1*r),
            ((m+1,i,r),.05*(m+1)),
            ((m+1,i,r+1),.05*(m+1))]
        terminal=5*i*(i-1)/(m*(m-1))
        total=terminal
        for key,rate in changes:
            if rate>0:
                rows.append(overflow if key[0]>cap else idx[key])
                cols.append(src);rates.append(rate);total+=rate
        rows.extend([dead,src]);cols.extend([src,src]);rates.extend([terminal,-total])
    Q=coo_matrix((rates,(rows,cols)),shape=(overflow+1,overflow+1)).tocsr()
    initial=np.zeros(overflow+1);initial[idx[M0,0,M0//2]]=1
    prob=expm_multiply(Q*T,initial)
    assert abs(prob.sum()-1)<1e-10
    return prob[:dead].sum(),prob[overflow]

def simulate(j,M0,count,seed,T=4.):
    # Continue trajectories without killing. Each carries its exact conditional survival.
    rng=np.random.default_rng(seed)
    m=np.full(count,M0,dtype=int);i=np.zeros(count,dtype=int);r=m//2
    t=np.zeros(count);H=np.zeros(count)
    active=np.arange(count)
    while len(active):
        a=active
        n=m[a];z=i[a];q=r[a];x=z/n
        rates=np.stack([.04*(n-z),.65*z*(n-z)/n,.4*x*x*(n-z),
                        .05*z,z*q/n,(.1+j*x)*(n-q),.1*q,.1*(n+1)])
        c=np.cumsum(rates,axis=0)
        dt=rng.exponential(1/c[-1])
        H[a]+=np.minimum(dt,T-t[a])*5*z*(z-1)/(n*(n-1))
        t[a]+=dt
        chosen=(c<rng.random(len(a))*c[-1]).sum(axis=0)
        active=a[t[a]<T]
        e=chosen[t[a]<T]
        i[active]+=(e<=2).astype(int)-np.isin(e,[3,4]).astype(int)
        r[active]+=(e==5).astype(int)-np.isin(e,[4,6]).astype(int)
        new=active[e==7]
        m[new]+=1
        r[new]+=rng.binomial(1,.5,len(new))
    assert np.all((i>=0)&(i<=m)&(r>=0)&(r<=m))
    survival=np.exp(-H)
    return survival.mean(),survival.std(ddof=1)/np.sqrt(count),m.mean()

def main():
    records=[]
    for j in feedback:
        lower,overflow=forward(j)
        ref=np.exp(-fluid(j,.04,5,np.array([4.]))[2,0])
        for M,count in [(8,30000),(80,6000),(400,2500)]:
            p,se,size=simulate(j,M,count,1017+M)
            if M==8:
                assert lower-5*se<p<lower+overflow+5*se
            records.append(dict(j=j,M=M,replicates=count,mean_final_size=size,simulated=p,se=se,
                                lower=lower if M==8 else np.nan,overflow=overflow if M==8 else np.nan,
                                fluid=ref))
    out=pd.DataFrame(records)
    out.to_csv(D/'finite.csv',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':main()

