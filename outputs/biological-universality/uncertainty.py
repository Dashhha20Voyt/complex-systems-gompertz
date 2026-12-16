"""Uncertainty of aggregate contrasts. Requires the same raw directory as analysis.py."""
from analysis import *
from scipy.stats import beta
def limits(d,n,alpha=.025):
    return np.array([beta.ppf(alpha,d,n-d+1),beta.ppf(1-alpha,d+1,n-d)])
def cluster_interval(g,key):
    # Score linearization of log rates, preserving shared clusters.
    scores=[]
    for old,v in g.groupby('old'):
        y=v.y.to_numpy()
        dt=v.dt.to_numpy()
        H=brentq(lambda a:(-np.expm1(-a*dt)).mean()-y.mean(),0,5)
        residual=y+np.expm1(-H*dt)
        deriv=(H*dt*np.exp(-H*dt)).sum()
        scores.append((1 if old else -1)*pd.Series(residual/deriv,index=v[key]).groupby(level=0).sum())
    s=pd.concat(scores,axis=1).fillna(0).sum(axis=1)
    return np.sqrt((s*s).sum()*len(s)/(len(s)-1))
out=[]
for k,v in a.iterrows():
    g=m[(m.species==k)&(m.method=='main')].set_index('stage')
    if k in ['mouse','naked']:
        o,y=g.loc['old'],g.loc['young']
        p0=limits(o.dead,y.dead+o.dead)
        bounds=p0/(1-p0)*y.exposure/o.exposure
        method='conditional Poisson approximation, fixed exposure'
    elif k=='dog':
        u=-np.log1p(-limits(6,163,.0125))
        v2=-np.log1p(-limits(19,100,.0125))
        bounds=v2/u[::-1]
        method='two binomial intervals, Bonferroni'
    else:
        if k=='human':
            h0=human_data[human_data.stage!='mid'].copy()
            h0['old']=h0.stage=='old'
            h0['dt']=4.
            se=cluster_interval(h0,'cluster')
        else:se=cluster_interval(t[t['sample']=='main'],'plot')
        bounds=np.exp(v.y+np.array([-1,1])*1.96*se)
        method='cluster score, log scale'
    out.append(dict(species=k,low=bounds[0],high=bounds[1],method=method))
ci=pd.DataFrame(out)
ci.to_csv(O/'intervals.csv',index=False)
# Reported standard errors of group means. In beagles the measured
# quantities are baseline and incremental output, hence a different gradient.
se_inputs={'dog':[(1.51,.13,1.92,.20),(1.26,.10,.94,.19)],
           'mouse':[(153,11,174,15),(138,13,212,3)],
           'naked':[(6,.3,11.5,.7),(6.1,.4,10.1,.5)],
           'pine':[(.97,.14,2.4,.4),(.57,.06,1.2,.1)]}
phys=[]
for k,groups in se_inputs.items():
    for corr in [-1,0,.5,1]:
        var=0
        for ordinary,so,load,sl in groups:
            if k=='dog':
                x=so*(1/(ordinary+load)-1/ordinary)
                y=sl/(ordinary+load)
            else:x,y=-so/ordinary,sl/load
            var+=x*x+y*y+2*corr*x*y
        l,u=a.loc[k,'Rratio']*np.exp(np.array([-1,1])*1.96*np.sqrt(var))
        phys.append(dict(species=k,assumed_corr=corr,low=l,high=u))
pd.DataFrame(phys).to_csv(O/'physiology_sensitivity.csv',index=False)
# The two populations with a positive implied exponent. This is post hoc.
pair=[]
for source,target in [('dog','human'),('human','dog')]:
    q=a.loc[source,'y']/a.loc[source,'x']
    pair.append(dict(source=source,target=target,q=q,forecast=np.exp(q*a.loc[target,'x']),observed=a.loc[target,'Hratio']))
pd.DataFrame(pair).to_csv(O/'two_species.csv',index=False)
print(ci.round(3))
print(pd.DataFrame(phys).query('assumed_corr==0').round(3))
print(pair)

