"""Binomial logit mixed model, joint fixed/random mode and Laplace ML for group SDs."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.linalg import helmert
from scipy.sparse.linalg import splu
from scipy.optimize import minimize
from scipy.special import expit
from transfer import individuals,OUT

def setup(first_only=False):
    a=individuals.load().dropna(subset=['Surv','logSize']).copy()
    cut=a.loc[a.Class.eq('A') & a.Year.le(2011),'logSize'].median()
    a['stage']=individuals.codes(a,cut,True).astype(int)
    if first_only:a=a.sort_values('Year').drop_duplicates(['Site','id'])
    g=a.groupby(['Region','Site','Year','stage']).Surv.agg(n='size',surv='sum').reset_index()
    g['d']=g.n-g.surv
    c=pd.read_csv(next(individuals.CACHE.glob('*Weather*'))).set_index(['ID1','Year'])
    baseline=c.reset_index().query('Year<2010').groupby('ID1')[['MAT','MAP']].mean()
    loc=list(zip(g.Site,g.Year+1))
    g['temp']=c.loc[loc,'MAT'].to_numpy()-baseline.loc[g.Site,'MAT'].to_numpy()
    g['rain']=np.log(c.loc[loc,'MAP'].to_numpy()/baseline.loc[g.Site,'MAP'].to_numpy())
    return g,cut

def fit(g,variant,weather=True):
    n=g.n.to_numpy();d=g.d.to_numpy();k=len(g)
    contrast=helmert(4).T*np.sqrt(4/3)
    stage=contrast[g.stage.to_numpy()]
    fixed=[np.ones((k,1)),stage,pd.get_dummies(g.Region,drop_first=True).to_numpy()]
    if weather:fixed.append(((g[['temp','rain']]-g[['temp','rain']].mean())/g[['temp','rain']].std()).to_numpy())
    X=sparse.csc_matrix(np.column_stack(fixed));p=X.shape[1]
    blocks=[];names=[];indices=[]
    for name,key,slopes in [('site',g.Site,False),('year',g.Year,False),('site_year',g.Site+'#'+g.Year.astype(str),False),
                            ('stage_site',g.Site,True),('stage_year',g.Year,True)]:
        groups,labels=pd.factorize(key,sort=True)
        mat=sparse.csr_matrix((np.ones(k),(np.arange(k),groups)),shape=(k,len(labels)))
        block=sparse.hstack([mat.multiply(stage[:,[j]]) for j in range(3)]) if slopes else mat
        indices.append(np.repeat(len(names),block.shape[1]));names.append(name);blocks.append(block)
    block=sparse.eye(k);indices.append(np.repeat(len(names),k));names.append('stage_site_year');blocks.append(block)
    Z=sparse.hstack(blocks,format='csc')
    group=np.concatenate(indices)
    def evaluate(theta,details=False):
        scales=np.exp(theta)
        A=sparse.hstack([X,Z.multiply(scales[group])],format='csc')
        pen=np.r_[np.zeros(p),np.ones(len(group))]
        v=np.zeros(len(pen));ridge=sparse.diags(pen,format='csc')
        def loss(v):
            eta=A@v
            return (n*np.logaddexp(0,eta)-d*eta).sum()+.5*np.dot(v[p:],v[p:])
        for _ in range(35):
            eta=A@v;u=expit(eta);w=n*u*(1-u)
            H=(A.T@(A.multiply(w[:,None]))+ridge).tocsc()
            grad=A.T@(n*u-d)+pen*v
            if max(abs(grad))<2e-6:break
            step=splu(H).solve(grad);base=loss(v);mult=1.
            while mult>1e-6 and loss(v-mult*step)>base+1e-9:mult*=.5
            v-=mult*step
        else:raise ArithmeticError('IRLS did not converge')
        h=splu(H[p:,p:].tocsc())
        val=loss(v)+.5*np.log(np.abs(h.U.diagonal())).sum()
        return (val,v,u,n,scales,names) if details else val
    starts=[np.log([.8,.4,.5,.5,.3,.2]),np.log([.3,.8,.2,.3,.6,.5])]
    opts=[minimize(evaluate,start,bounds=[(-5,2)]*len(start),method='L-BFGS-B',
                   options={'ftol':5e-10,'gtol':3e-4,'maxiter':150,'eps':2e-5}) for start in starts]
    best=min(opts,key=lambda o:o.fun)
    assert best.success,(best.message,best.fun)
    val,v,u,n,scales,names=evaluate(best.x,True)
    effects=contrast@v[1:4];stage_sd=np.std(effects)
    print(variant,'optima',[(o.success,round(o.fun,4)) for o in opts],flush=True)
    stats=dict(variant=variant,rows=int(sum(n)),cells=k,sites=g.Site.nunique(),years=g.Year.nunique(),nll=val,
               start_spread=max(o.fun for o in opts)-val,binomial_rms_se=np.sqrt(np.mean(u*(1-u)/n)),
               stage_fixed_sd=stage_sd,**dict(zip(names,scales)),**{f'coefficient_stage_{j}':e for j,e in enumerate(effects)})
    # Probability-scale decomposition in a balanced reference population. Calendar and
    # site are random, stage uniform, covariates at fixed reference, n sampled across cells.
    # Law of total variance with Gaussian quadrature, in the declared order of factors.
    from scipy.special import roots_hermitenorm
    nodes,weights=roots_hermitenorm(36);weights=weights/np.sqrt(2*np.pi)
    base=v[0]+effects
    variances=scales**2;total=variances.sum()
    def moments(known):
        rest=max(0.,total-known)
        grid=base[:,None,None]+np.sqrt(known)*nodes[None,:,None]+np.sqrt(rest)*nodes[None,None,:]
        mean=expit(grid)@weights
        return np.mean(mean@weights),np.mean((mean**2)@weights)
    mean,second=moments(0.)
    pieces={'stage':second-mean**2}
    for j,key in enumerate(names):
        _,nxt=moments(sum(variances[:j+1]));pieces[key]=nxt-second;second=nxt
    pieces['binomial']=(mean-second)*np.mean(1/n)
    assert min(pieces.values())>-1e-8
    for key,val in pieces.items():stats['ref_share_'+key]=val/sum(pieces.values())
    return stats

if __name__=='__main__':
    rows=[]
    for first,weather,label in [(False,True,'all_with_weather'),(True,True,'first_record_only'),(False,False,'all_without_weather')]:
        g,cut=setup(first)
        if not rows:g.to_csv(OUT/'binomial_counts.csv',index=False)
        ans=fit(g,label,weather);ans['size_cut']=cut;rows.append(ans)
        pd.DataFrame(rows).to_csv(OUT/'hierarchy.csv',index=False)
