"""Site-separated prediction and symmetric Kitagawa decomposition. Run after prepare.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

OUT = Path(__file__).resolve().parent
RNG_SEED = 2601212
REPS = 1500

def kitagawa():
    d = pd.read_csv(OUT/'age_panel.csv.gz').dropna(subset=['dry_recent','dry_follow'])
    d = d[(d.age<50)|(d.age>=150)].copy()
    d['old'] = (d.age>=150).astype(int)
    d['stratum'] = d.state+'_'+(d.dry_recent>=.25).astype(int).astype(str)+'_'+(d.dry_follow>=.25).astype(int).astype(str)
    d['known'] = d.lo.eq(d.hi).astype(int)
    rows, cells, supports = [], [], []
    for sp, a in d.groupby('SPCD'):
        keep = []
        for e, v in a.groupby('stratum'):
            k = v.groupby(['old','sign']).known.sum()
            eligible = len(k)==4 and k.min()>0 and v.groupby('old').site.nunique().min()>=5
            supports.append(dict(species=sp,stratum=e,eligible=eligible,trees=len(v)))
            if eligible:
                keep.append(e)
        ds = a[a.stratum.isin(keep)].copy()
        env = pd.Categorical(ds.stratum,categories=keep).codes.astype(int)
        ix = env*4+ds.old.to_numpy()*2+ds.sign.to_numpy()
        sites,pl = np.unique(ds.site,return_inverse=True)
        m = 4*len(keep)
        w = np.bincount(env)/len(ds)
        def summarize(tree_weights):
            def count(values):
                return np.bincount(ix,weights=tree_weights*values,minlength=m).reshape(-1,2,2)
            n, kn, positive, possible = [count(v) for v in (1,ds.known,ds.lo,ds.hi)]
            p = n/n.sum(axis=2,keepdims=True)
            q = positive/kn
            lower, upper = positive/n,possible/n
            # Each component is linear in q; derive joint-identification bounds
            # for that component with the same unknown outcomes in both summands.
            dp = (p[:,1,:]-p[:,0,:])/2
            mean_p = p.mean(axis=1)
            structure = np.stack((dp,dp),axis=1)
            within = np.stack((-mean_p,mean_p),axis=1)
            total = structure+within
            assert np.allclose(total,np.stack((-p[:,0,:],p[:,1,:]),axis=1))
            coeffs = [structure,within,total,within*np.array([1,0]),within*np.array([0,1])]
            out = []
            for c in coeffs:
                c = c*w[:,None,None]
                out.append([np.sum(c*q), np.where(c>=0,c*lower,c*upper).sum(),
                            np.where(c>=0,c*upper,c*lower).sum()])
            return np.array(out),p,q,lower,upper,n,kn
        point,p,q,lower,upper,n,kn = summarize(np.ones(len(ds)))
        assert abs(point[0,0]+point[1,0]-point[2,0])<1e-12
        for j,e in enumerate(keep):
            for age in [0,1]:
                for sign in [0,1]:
                    cells.append(dict(species=sp,stratum=e,weight=w[j],old=age,sign=sign,
                                      n=int(n[j,age,sign]),determinate=int(kn[j,age,sign]),p=p[j,age,sign],
                                      q=q[j,age,sign],q_low=lower[j,age,sign],q_high=upper[j,age,sign]))
        rng = np.random.default_rng(RNG_SEED)
        draws = np.array([summarize(rng.exponential(size=len(sites))[pl])[0][:,0] for _ in range(REPS)])
        for i,name in enumerate(['composition','within','total','within_without_sign','within_with_sign']):
            lb,ub=np.quantile(draws[:,i],[.025,.975])
            rows.append(dict(species=sp,component=name,estimate=point[i,0],sample_lo=lb,sample_hi=ub,
                             ident_lo=point[i,1],ident_hi=point[i,2],trees=len(ds),sites=len(sites),
                             total_eligible=len(a),strata=len(keep),unresolved=int((ds.known==0).sum())))
    pd.DataFrame(cells).to_csv(OUT/'age_cells.csv',index=False)
    pd.DataFrame(supports).to_csv(OUT/'age_support.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'kitagawa.csv',index=False)

def features(d):
    p = pd.DataFrame(index=d.index)
    p['douglas_fir'] = d.SPCD.eq(202).astype(int)
    p['log_age'] = np.log(d.age)
    p['log_diameter'] = np.log(d.diameter)
    p['elevation'] = d.ELEV
    p['drought_prior'] = d.dry_old
    p['drought_recent'] = d.dry_recent
    p['log_recent_growth'] = np.log1p(d.recent)
    p['slowdown'] = d.slow
    p['large_drop'] = ((2*d.recent<=d.prior) & (d.slow>=.508-1e-10)).astype(int)
    return p

def train(d, columns):
    x = features(d)[columns].to_numpy(float)
    mu, sigma = x.mean(axis=0),x.std(axis=0)
    x = np.column_stack((np.ones(len(x)),(x-mu)/sigma))
    y = d.lo.to_numpy()
    def objective(b):
        z = x@b
        loss = (np.logaddexp(0,z)-y*z).sum()+.5*(b[1:]@b[1:])
        grad = x.T@(expit(z)-y)
        grad[1:] += b[1:]
        return loss,grad
    fit = minimize(objective,np.zeros(x.shape[1]),method='L-BFGS-B',jac=True,
                   options={'ftol':1e-14,'gtol':1e-7,'maxiter':600})
    if not fit.success:
        raise RuntimeError(fit.message)
    return mu,sigma,fit.x

def forecast(d, columns, params):
    mu,sigma,b = params
    return expit(b[0]+((features(d)[columns].to_numpy(float)-mu)/sigma)@b[1:])

def auc(y,p):
    n = y.sum()
    return (rankdata(p)[y==1].sum()-n*(n+1)/2)/(n*(len(y)-n)) if 0<n<len(y) else np.nan

def growth(all_causes=False):
    d = pd.read_csv(OUT/'cores.csv.gz',dtype={'site':str,'tree':str}).dropna(subset=['dry_old','dry_recent','dry_follow','ELEV']).copy()
    prefix = 'all_causes_' if all_causes else ''
    if all_causes:
        d['lo'],d['hi'] = d.all_lo,d.all_hi
    d['known'] = d.lo.eq(d.hi)
    trainset = d[d.state.eq('OR') & d.known]
    wa = d[d.state.eq('WA')].copy()
    assert not set(trainset.site)&set(wa.site)
    assert not set(trainset.tree)&set(wa.tree)
    columns = list(features(trainset))
    models = {'base':columns[:-3],'recent':columns[:-2],'change':columns[:-1],
              'threshold':columns[:-2]+['large_drop']}
    coefficients, contrasts, overall = [],[],[]
    for name,cols in models.items():
        par = train(trainset,cols)
        wa['pred_'+name] = forecast(wa,cols,par)
        for c,mu,sig,b in zip(['intercept']+cols,[0,*par[0]],[1,*par[1]],par[2]):
            coefficients.append(dict(model=name,term=c,train_mean=mu,train_sd=sig,coefficient=b))
    if not all_causes:
        wa.to_csv(OUT/'validation_predictions.csv.gz',index=False)
    validation = wa[~wa.previous_site]
    groups = {'new_WA':validation,'new_WA_dry':validation[validation.dry_follow>=.25],
              'new_WA_less_dry':validation[validation.dry_follow<.25],
              'new_WA_pine':validation[validation.SPCD.eq(122)],
              'new_WA_douglas':validation[validation.SPCD.eq(202)],
              'previous_WA':wa[wa.previous_site]}
    for g,v in groups.items():
        z = v[v.known]
        y = z.lo.to_numpy()
        for name in models:
            pred = z['pred_'+name].to_numpy()
            overall.append(dict(group=g,model=name,n_all=len(v),plots_all=v.site.nunique(),n=len(z),
                            plots=z.site.nunique(),events=y.sum(),mean_pred=pred.mean(),observed=y.mean(),
                            brier=((pred-y)**2).mean(),auc=auc(y,pred)))
        for before,after in [('base','recent'),('recent','change'),('base','change'),('recent','threshold')]:
            # Positive gain means the second model has smaller error.
            p0,p1 = z['pred_'+before].to_numpy(),z['pred_'+after].to_numpy()
            gain = (p0-y)**2-(p1-y)**2
            sites,idx = np.unique(z.site,return_inverse=True)
            sums = np.bincount(idx,weights=gain)
            ns = np.bincount(idx)
            rng = np.random.default_rng(RNG_SEED)
            sw = rng.exponential(size=(REPS,len(sites)))
            lb,ub = np.quantile((sw@sums)/(sw@ns),[.025,.975])
            v0,v1 = v['pred_'+before].to_numpy(),v['pred_'+after].to_numpy()
            g1 = (v0-v.lo)**2-(v1-v.lo)**2
            g2 = (v0-v.hi)**2-(v1-v.hi)**2
            contrasts.append(dict(group=g,before=before,after=after,gain=gain.mean(),sample_lo=lb,sample_hi=ub,
                                  ident_lo=np.minimum(g1,g2).mean(),ident_hi=np.maximum(g1,g2).mean()))
    pd.DataFrame(coefficients).to_csv(OUT/(prefix+'frozen_coefficients.csv'),index=False)
    pd.DataFrame(overall).to_csv(OUT/(prefix+'validation.csv'),index=False)
    pd.DataFrame(contrasts).to_csv(OUT/(prefix+'score_differences.csv'),index=False)
    print('Training OR:',len(trainset),trainset.site.nunique(),int(trainset.lo.sum()),'total',sum(d.state.eq('OR')))
    print(pd.DataFrame(overall).query("group=='new_WA'").to_string(index=False))
    print(pd.DataFrame(contrasts).query("before=='recent'").to_string(index=False))

if __name__=='__main__':
    kitagawa()
    growth()
    growth(all_causes=True)
