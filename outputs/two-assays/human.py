"""Independent survey cycle validation, same horizon and same standard population for every age."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from test import shape

OUT=Path(__file__).resolve().parent
RAW=OUT.parents[1]/'work/two-assays'
def data(y):
    a=y==1999
    def read(name):return pd.read_sas(RAW/(name+'.xpt'))
    x=read('SSCYST_A' if a else 'SSCYST_B')
    cr='LBXSCR' if a else 'LBDSCR'
    d=read('DEMO' if a else 'DEMO_B')[['SEQN','RIDAGEYR','RIAGENDR','SDMVSTRA','SDMVPSU']]
    for new in [read('LAB18' if a else 'L40_B')[['SEQN',cr]],d,read('SMQ' if a else 'SMQ_B')[['SEQN','SMQ020','SMQ040']]]:
        x=x.merge(new,on='SEQN',validate='1:1')
    rows=[]
    for l in (RAW/f'mort_{y}.dat').read_text().splitlines():
        if l[14:15]!='1' or l[15:16] not in ['0','1'] or l[45:48].strip() in ['','.']:continue
        rows.append((int(l[:6]),int(l[15]),l[16:19],int(l[45:48])))
    x=x.merge(pd.DataFrame(rows,columns=['SEQN','dead','cause','months']),on='SEQN',validate='1:1')
    x=x[x.RIDAGEYR.between(60,79)&x.WTSCY4YR.gt(0)&x.SSCYPC.notna()&x[cr].notna()].copy()
    x=x[x.SMQ020.eq(2)|(x.SMQ020.eq(1)&x.SMQ040.isin([1,2,3]))].copy()
    assert (x.dead.eq(1)|x.months.ge(120)).all()
    x['d']=(x.dead.eq(1)&x.months.le(120)).astype(int)
    x['renal']=(x.d.eq(1)&x.cause.eq('009')).astype(int)
    x['age']=((x.RIDAGEYR-60)//5).astype(int)
    x['env']=x.RIAGENDR.astype(int).astype(str)+'/'+(x.SMQ020.eq(1)&x.SMQ040.isin([1,2])).astype(int).astype(str)
    stdcr=(1.013*x[cr]+.147) if a else x[cr]
    x['A']=(stdcr>np.where(x.RIAGENDR.eq(1),1.2,1.0)).astype(int)
    x['cys_std']=1.12*(x.SSCYPC-.12)
    x['B']=(x.cys_std>=1.).astype(int)
    x['cycle']=y
    return x

def mean(g,col):
    return np.average(g[col],weights=g.WTSCY4YR) if len(g) else np.nan

def run(z,threshold):
    z=z.copy()
    z['B']=(z.cys_std>=threshold).astype(int)
    z['score']=z.A+z.B
    z['any']=z.score.ge(1);z['both']=z.score.eq(2)
    cover=[];forecasts=[]; order=[]
    for y,h in z.groupby('cycle'):
        for what,dc in [('renal',h[h.renal==1]),('all',h[h.d==1])]:
            cover.append(dict(threshold=threshold,cycle=y,outcome=what,n=len(h),events=len(dc),
                    cr_positive=dc.A.sum(),cys_positive=dc.B.sum(),either=dc['any'].sum(),
                    missed_both=(~dc['any']).sum(),both=dc.both.sum()))
    for y in [1999,2001]:
        a=z[z.cycle==y];v=z[z.cycle!=y]
        assert set(a.SEQN).isdisjoint(v.SEQN)
        envs=sorted(z.env.unique())
        # Standard population uses donor distribution of sex and smoking at entry,
        # independently of age and mortality. Weights remain fixed for the test cycle.
        weights=a.groupby('env').WTSCY4YR.sum();weights=weights/weights.sum()
        tails={}
        for e in envs:
            p=[]
            for k in range(4):
                group=a[(a.env==e)&(a.age==k)]
                p.append([mean(group,j) for j in ['any','both']])
            tails[e]=np.array(p)
            for j in range(3):
                delta=tails[e][j+1]-tails[e][j]
                order.append(dict(threshold=threshold,donor=y,env=e,younger_group=j,
                    any_difference=delta[0],both_difference=delta[1],dominates=bool((delta>=0).all())))
        for out in ['d','renal']:
            for method in ['one_marker','two_markers','donor_age_only','observed']:
                for age in range(4):
                    est=[];target=v[v.age==age]
                    for e in envs:
                        donor_e=a[a.env==e];g=donor_e[donor_e.age==age]
                        if method=='observed':
                            p=mean(target[target.env==e],out)
                        elif method=='donor_age_only':
                            p=mean(g,out)
                        else:
                            col='A' if method=='one_marker' else 'score'
                            # Direct tabulation of external horizon risks, independent of age.
                            p=0.
                            for score,h in g.groupby(col):
                                p+=h.WTSCY4YR.sum()/g.WTSCY4YR.sum()*mean(donor_e[donor_e[col]==score],out)
                        est.append(weights[e]*p)
                    forecasts.append(dict(threshold=threshold,donor=y,outcome=out,method=method,age=age,
                         rate=sum(est),validation_n=len(target),validation_events=target[out].sum()))
    return cover,forecasts,order


def design_uncertainty(z):
    """Stratified delete-PSU jackknife, re-estimating donor weights, risks and prevalence."""
    env=pd.Categorical(z.env).codes
    j=len(np.unique(env));weights=z.WTSCY4YR.to_numpy()
    age=z.age.to_numpy();score=(z.A+z.B).to_numpy();single=z.A.to_numpy()
    is_donor=z.cycle.to_numpy()==1999;out=z.d.to_numpy()
    def compose(w):
        wa=w*is_donor;wv=w*(~is_donor)
        def sums(ix,weight,k):return np.bincount(ix,weights=weight,minlength=k)
        mix=sums(env,wa,j);mix/=mix.sum()
        ix=env*4+age
        count=sums(ix,wa,j*4).reshape(j,4)
        def by_age(w):
            return (sums(ix,w*out,j*4)/sums(ix,w,j*4)).reshape(j,4).T@mix
        ref=by_age(wv);demo=by_age(wa)
        def predict(s,levels):
            u=env*levels+s
            n=sums(u,wa,j*levels)
            rate=np.divide(sums(u,wa*out,j*levels),n,out=np.zeros_like(n),where=n>0)
            mass=sums(ix*levels+s,wa,j*4*levels).reshape(j,4,levels)
            return ((mass*rate.reshape(j,1,levels)).sum(axis=2)/count).T@mix
        one=predict(single,2);two=predict(score,3)
        err=lambda x:np.mean(abs(ref-x))
        return np.r_[ref,ref[-1]-ref[0],two[-1]-two[0],err(two)-err(one),err(two)-err(demo)]
    theta=compose(weights);var=np.zeros_like(theta);df=0
    for (cycle,stratum),g in z.groupby(['cycle','SDMVSTRA']):
        idx=g.index.to_numpy()
        units=g.SDMVPSU.unique()
        assert len(units)>=2
        estimates=[]
        for u in units:
            w=weights.copy();w[idx]*=np.where(g.SDMVPSU==u,0,len(units)/(len(units)-1))
            estimates.append(compose(w))
        estimates=np.array(estimates)
        var+=(len(units)-1)/len(units)*np.sum((estimates-estimates.mean(axis=0))**2,axis=0)
        df+=len(units)-1
    from scipy.stats import t
    width=t.ppf(.975,df)*np.sqrt(var)
    names=['age60','age65','age70','age75','observed_old_minus_young','two_old_minus_young','mae_two_minus_one','mae_two_minus_age_only']
    pd.DataFrame(dict(contrast=names,estimate=theta,low=theta-width,high=theta+width,df=df)).to_csv(OUT/'human_uncertainty.csv',index=False)

if __name__=='__main__':
    panel=OUT/'inputs/human_panel.csv.gz'
    if '--from-panel' in sys.argv:
        x=pd.read_csv(panel)
    else:
        x=pd.concat([data(y) for y in [1999,2001]],ignore_index=True)
        panel.parent.mkdir(exist_ok=True)
        x['subject_nr']=np.arange(len(x))
        x=x['subject_nr WTSCY4YR SDMVSTRA SDMVPSU d renal age env A B cys_std cycle'.split()].rename(columns={'subject_nr':'SEQN'})
        x.to_csv(panel,index=False)
    design_uncertainty(x)
    res=[run(x,t) for t in [1.,1.2]]
    for j,key in enumerate(['coverage','transfer','ordering']):
        pd.DataFrame([row for r in res for row in r[j]]).to_csv(OUT/f'human_{key}.csv',index=False)
    print(pd.DataFrame(res[0][0]).to_string(index=False))
    f=pd.DataFrame(res[0][1])
    for (y,o),h in f.groupby(['donor','outcome']):
        p=h.pivot(index='age',columns='method',values='rate')
        print(y,o,p.round(3).to_string(),{k:shape(v.to_numpy()) for k,v in p.items()})
