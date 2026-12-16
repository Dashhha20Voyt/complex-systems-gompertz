"""Out-of-site test allowing any common site-year log-odds intercept."""
import numpy as np
import pandas as pd
from scipy.special import expit,logit
from scipy.stats import binom
from scipy.optimize import brentq
from transfer import OUT

def conditional_logprob(n,d,offset):
    deaths=sum(d)
    if deaths in (0,sum(n)):return 0.
    tilt=brentq(lambda b:n@expit(b+offset)-deaths,-80.,80.)
    p=expit(tilt+offset)
    mass=np.ones(1)
    for ni,pi in zip(n,p):
        mass=np.convolve(mass,binom.pmf(np.arange(ni+1),ni,pi))[:deaths+1]
    return binom.logpmf(d,n,p).sum()-np.log(mass[deaths])

if __name__=='__main__':
    rows=[]
    z=pd.read_csv(OUT/'levels.csv').query("source=='tagged'")
    for (site,year),g in z.groupby(['site','year']):
        n=g.n1.astype(int).to_numpy();d=np.rint(n*g.obs).astype(int).to_numpy()
        if len(n)<2 or d.sum() in [0,n.sum()]:continue
        odds=logit(((g.pred*g.n0+.5)/(g.n0+1)).to_numpy())
        actual=conditional_logprob(n,d,odds);base=conditional_logprob(n,d,np.zeros(len(n)))
        assert np.isclose(conditional_logprob(n,d,odds+2),actual)
        rows.append(dict(site=site,year=year,n=n.sum(),deaths=d.sum(),cells=len(n),gain_log=actual-base))
    df=pd.DataFrame(rows);df.to_csv(OUT/'conditional_score.csv',index=False)
    print(len(df),df.site.nunique(),int(df.n.sum()),df.gain_log.sum(),(df.gain_log>0).sum())
