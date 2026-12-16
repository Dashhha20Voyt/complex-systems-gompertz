"""Leave one population out. Baseline cohort begins on day 14 from egg."""
import io
import sys
from pathlib import Path
import numpy as np
import pandas as pd

src, out = map(Path, sys.argv[1:3])
raw = src.read_text().split('# Data from the preliminary')[0]
full = pd.read_csv(io.StringIO(raw), sep=r'\s+', comment='#')
f = full[full.treatment.lt(7)].copy()
print('Pre-entry positives excluded', int(f.smurf.between(1,13).sum()))
f=f.loc[~f.smurf.between(1,13)].copy()
f['lag'] = f.death - f.smurf
assert (f.smurf.eq(0) | (f.smurf.ge(14) & f.lag.ge(0))).all()
bands = [(i,i+9) for i in range(14,124,10)]
ages = []
for lo,hi in bands:
    for (pop,sex,dye), g in f.groupby(['population','sex','treatment'],dropna=False):
        marked = g.smurf.between(lo,hi)
        end = g.smurf.where(g.smurf.gt(0),g.death)
        ages.append(dict(population=pop,sex=sex,dye=dye,lo=lo,hi=hi,
            n_at_risk=((end>=lo)).sum(),first=marked.sum(),
            at_risk_days=(end.clip(upper=hi)-lo+1).clip(lower=0).sum(),
            positive_before_death=(marked & g.lag.gt(0)).sum(),
            median_lag=g.loc[marked,'lag'].median(),mean_lag=g.loc[marked,'lag'].mean()))
pd.DataFrame(ages).to_csv(out/'fly_age_cells.csv',index=False)
f.loc[f.smurf.gt(0)].groupby(['smurf','lag'],as_index=False).size().to_csv(out/'fly_registered_delays.csv',index=False)
print('Observed',len(full),len(f),f.smurf.gt(0).sum(),'unknown sex',f.sex.isna().sum(),
      'lag counts',f.loc[f.smurf.gt(0),'lag'].value_counts().sort_index().to_dict())
for lo,hi in bands:
    g=f[f.smurf.between(lo,hi)]
    end=f.smurf.where(f.smurf.gt(0),f.death)
    dd=(end.clip(upper=hi)-lo+1).clip(lower=0).sum()
    print(lo,len(g),int(dd),g.lag.median() if len(g) else '-')

# No test mortality is used to construct the external-only predictions.
# The second forecast updates them with observed marker ages in the test group.
n_days=145
def density(dates,n):
    return np.bincount(np.asarray(dates,dtype=int),minlength=n_days)[:n_days]/n

def prob(mass,lo,hi):
    remaining=1-mass[:lo].sum()
    return mass[lo:hi+1].sum()/remaining if remaining>1e-10 else np.nan

rng=np.random.default_rng(20261211)
forecasts=[]
contrasts=[]
for pop in sorted(f.population.unique()):
    train=f[f.population.ne(pop)&f.sex.notna()]
    test=f[f.population.eq(pop)&f.sex.notna()]
    keys=['sex','treatment']
    actual=np.zeros(n_days)
    boots=np.zeros((2000,n_days))
    pred={k:np.zeros(n_days) for k in ['external_all','external_prior','external_paired_all',
               'external_paired_prior','update_all','update_prior','external_all_cause_reference']}
    for k,sub in test.groupby(keys):
        donors=train[(train.sex==k[0])&(train.treatment==k[1])]
        pred['external_all_cause_reference']+=density(donors.death,len(donors))/12
        p=density(sub.death,len(sub))
        actual+=p/12
        boots+=rng.multinomial(len(sub),p,size=len(boots))/len(sub)/12
        for variant in ['all','prior']:
            ma=donors.smurf.gt(0)
            mb=sub.smurf.gt(0)
            if variant=='prior':
                ma &= donors.lag.gt(0)
                mb &= sub.lag.gt(0)
            delays=donors.loc[ma,'lag']
            assert len(delays)>0
            kernel=density(delays,len(delays))
            paired=donors.loc[ma,'smurf']+delays
            pred['external_paired_'+variant]+=density(paired,len(donors))/12
            for label,starts,denom in [('external',donors.loc[ma,'smurf'],len(donors)),('update',sub.loc[mb,'smurf'],len(sub))]:
                pred[label+'_'+variant]+=np.convolve(density(starts,denom),kernel)[:n_days]/12
    assert test.groupby(keys).ngroups==12
    def marked_risk_given_survival(lo,hi):
        survivors=1-pred['external_all_cause_reference'][:lo].sum()
        return pred['external_paired_prior'][lo:hi+1].sum()/survivors if survivors>1e-10 else np.nan
    for lo,hi in bands:
        forecasts.append(dict(population=pop,test_n=len(test),lo=lo,hi=hi,observed=prob(actual,lo,hi),
                              external_prior_with_all_cause_survival=marked_risk_given_survival(lo,hi),
                              **{k:prob(m,lo,hi) for k,m in pred.items()}))
    bs1=boots[:,24:34].sum(1)/(1-boots[:,:24].sum(1))
    bs2=boots[:,44:54].sum(1)/(1-boots[:,:44].sum(1))
    diff=lambda m:prob(m,44,53)-prob(m,24,33)
    contrasts.append(dict(population=pop,observed=diff(actual),lo95=np.quantile(bs2-bs1,.025),
                 external_prior_with_all_cause_survival=marked_risk_given_survival(44,53)-marked_risk_given_survival(24,33),
                 hi95=np.quantile(bs2-bs1,.975),**{k:diff(m) for k,m in pred.items()}))
pd.DataFrame(forecasts).to_csv(out/'fly_forecasts.csv',index=False)
tab=pd.DataFrame(contrasts)
tab.to_csv(out/'fly_contrasts.csv',index=False)
print(tab.round(3).to_string(index=False))
