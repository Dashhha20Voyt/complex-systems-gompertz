"""Exploratory: allow a change from a sampled zero to a positive point estimate."""
import numpy as np
import pandas as pd
from analyze import OUT
from predict import classify, CONTRASTS

def zero_safe(p):
    p=np.asarray(p)
    if not np.isfinite(p).all():return 'unclear'
    pairs=CONTRASTS if len(p)==4 else [(0,1)]
    tags=[]
    for i,j in pairs:
        if p[i]==p[j]==0:
            tags.append('mixed')  # two unobserved events give no evidence of equivalence
        elif p[j]>1.25*p[i]:
            tags.append('up')
        elif p[i]>1.25*p[j]:
            tags.append('down')
        else:
            tags.append('flat')
    return classify(tags)

if __name__=='__main__':
    c=pd.read_csv(OUT/'curves.csv')
    t=pd.read_csv(OUT/'tests.csv')
    rows=[]
    for r in t[(t.support=='main')&(t.variant=='main')].itertuples():
        g=c[(c.region==r.region)&(c.species==r.species)&c.full&(c.variant=='main')].sort_values('band')
        rows.append(dict(species=r.species,region=r.region,groups=r.groups,
                         primary=r.joint_class,zero_safe=zero_safe(g.joint),
                         independent=zero_safe(g.independent),observed=r.obs))
    f=pd.read_csv(OUT/'fir_ages.csv')
    rows.append(dict(species='Abies lasiocarpa',region='CO-UT-WY',groups=4,
                     primary=f.joint_class.iloc[0],zero_safe=zero_safe(f.joint),
                     independent=zero_safe(f.independent),observed=f.observed_class.iloc[0]))
    s=pd.DataFrame(rows)
    s.to_csv(OUT/'zero_sensitivity.csv',index=False)
    print(s[s.primary.ne(s.zero_safe)].to_string(index=False))
