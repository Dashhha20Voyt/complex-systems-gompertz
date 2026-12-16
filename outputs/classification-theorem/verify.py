"""Independent forward-state checks, graph verification and near-critical scaling."""
from experiment import *
from scipy.stats import poisson
from scipy.sparse.linalg import expm_multiply
from scipy.sparse import lil_matrix

def forward():
    # Direct killed Markov chain on counts of two defect types.
    # An overflow goes to a separate absorbing state. Its probability bounds truncation error.
    B=np.array([[.15,.42],[.28,.05]])
    repair=np.array([1.25,1.05])
    inflow=np.array([.14,.18])
    mean=np.array([.45,.3])
    fatal=np.array([.16,.22])
    N=1;eps=1.
    cap=26
    states=[(i,j) for i in range(cap+1) for j in range(cap+1-i)]
    index={s:i for i,s in enumerate(states)}
    death=len(states);overflow=death+1
    Q=lil_matrix((overflow+1,overflow+1))
    start=np.zeros(overflow+1)
    for i,state in enumerate(states):
        n=np.array(state)
        start[i]=poisson.pmf(n,mean).prod()
        Q[i,death]=n@fatal
        for e,a,b in zip(np.eye(2,dtype=int),inflow+n@B,repair*n):
            Q[i,index.get(tuple(n+e),overflow)]+=a
            if b:Q[i,index[tuple(n-e)]]+=b
        Q[i,i]=-Q[i,:].sum()
    start[overflow]=1-start.sum()
    times=np.linspace(0,8,41)
    p=expm_multiply(Q.tocsr().T,start,start=0,stop=8,num=len(times))
    H,h=solve(B,repair,mean,inflow,fatal,N,eps,8)(times)
    lower=p[:,:death].sum(axis=1)
    upper=lower+p[:,overflow]
    assert np.all(lower-2e-10<=np.exp(-H)) and np.all(np.exp(-H)<=upper+2e-10)
    assert np.max(p[:,overflow])<1e-6
    print('Direct chain, max overflow and distance from lower survival:',p[:,overflow].max(),abs(np.exp(-H)-lower).max())

def crossover():
    records=[]
    B=matrix('double')
    C=parameters('double',1.)[1]
    u=np.linspace(.05,2.4,101)
    for N,eps in [(10000,1e-7),(1000000,1e-10),(10000000,1e-13)]:
        scale=np.sqrt(N*eps*C)
        for theta in [-2.,0.,2.]:
            d=delta-theta*scale
            t=u/scale
            H,h=solve(B,d,m,nu,k,N,eps,t.max())(t)
            limit=u*u/2 if theta==0 else (np.expm1(theta*u)-theta*u)/theta**2
            records.append(dict(N=N,eps=eps,theta=theta,repair=d,max_survival_error=abs(np.exp(-H)-np.exp(-limit)).max()))
    df=pd.DataFrame(records)
    df.to_csv(D/'crossover.csv',index=False)
    print(df.to_string(index=False))
    for _,v in df.groupby('theta'):
        assert np.all(np.diff(v.max_survival_error)<0)

def checks():
    # Independent spectral values from the three graph symmetries.
    expected={'path':2*np.cos(np.pi/11),'double':delta,'star':3.}
    for name in graphs:
        assert len(graphs[name])==9
        assert abs(eigh(matrix(name))[0][-1]-expected[name])<1e-12
    data=pd.read_csv(D/'results.csv')
    s=data[(data.graph=='star')&(data.N==10000)].iloc[0]
    assert s.star_uniform_bound<.032 and s.max_relative_hazard_error<.008
    assert np.all(data.groupby('graph').head(3).groupby('graph').max_survival_error.apply(lambda v:np.all(np.diff(v)<0)))
    # Shortest path of two transmissions, then a lethal transition. Leading term t^3/6.
    B=np.diag(np.ones(2),1)
    t=np.array([.1,.01,.001])
    H,h=solve(B,1.,np.array([1.,0.,0.]),np.zeros(3),np.array([0.,0.,1.]),1,1.,.1)(t)
    assert abs(H[-1]/(t[-1]**3/6)-1)<.003
    print('Graph spectra, convergence, short-time paths and finite Gompertz bound checked.')

def slopes():
    # Evaluate the exact log slope by the differentiated backward equation.
    B=matrix('star')
    records=[]
    for N,eps in [(100,1e-4),(10000,1e-7),(1000000,1e-10)]:
        rho,C,time,_,_=parameters('star',N*eps)
        t=time(np.linspace(-2,1.5,351))
        def rhs(_,y):
            return (1-eps*y)*(k+B@y)-delta*y
        sol=solve_ivp(rhs,(0,t.max()),np.zeros(10),method='DOP853',rtol=1e-11,atol=1e-13,t_eval=t)
        assert sol.success
        y=sol.y
        v=(1-eps*y)*(k[:,None]+B@y)-delta*y
        dv=(1-eps*y)*(B@v)-(delta+eps*(k[:,None]+B@y))*v
        slope=(m@dv+nu@v)/(m@v+nu@y)
        records.append(dict(N=N,eps=eps,rho=rho,minimum=slope.min(),maximum=slope.max(),
                            max_error=np.abs(slope-rho).max()))
    out=pd.DataFrame(records)
    assert np.all(np.diff(out.max_error)<0)
    out.to_csv(D/'slopes.csv',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':
    forward()
    crossover()
    checks()
    slopes()

