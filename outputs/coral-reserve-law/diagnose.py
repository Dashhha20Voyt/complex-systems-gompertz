"""Checks after scoring: recover effective rates, conditional-count identity, shared shocks."""
import numpy as np
import pandas as pd
from analysis import OUT,KEY,load,matches,forecast,interval

fits=pd.read_csv(OUT/"fits.csv",dtype={"omit":str}).query("omit=='none'")
observed=pd.read_csv(OUT/"observed.csv")
records=[]
for f in fits.itertuples():
    p,ages=load(f.study)
    g=p[p.climate.eq(f.climate)]
    donor=g[g.tank.ne(f.tank)]
    target=g[g.tank.eq(f.tank)]
    if f.study=="light":
        donor=donor[donor.expt.eq(1)]
        target=target[target.expt.eq(2)]
    tr=matches(donor,*ages[:2])
    samples=[tr.n_next[tr.n.eq(i)] for i in [1,2]]
    freq=[v.eq(1).mean() for v in samples]
    ratio=freq[1]/freq[0] if freq[0]>0 else np.nan
    proj=fits[fits.study.eq(f.study)&fits.climate.eq(f.climate)].iloc[0]
    q=observed[(observed.study==f.study)&(observed.climate==f.climate)].iloc[0]
    # lambda_birth = b * log((1-a)/(1-b)) / ((b-a)*duration).
    scale=(np.log1p((f.b-f.a)/(1-f.b))/(f.b-f.a)
           if abs(f.b-f.a)>1e-10 else 1/(1-f.a))/(ages[1]-ages[0])
    s=target.pivot(index=KEY,columns="age",values="alive")
    initial=target[target.age.eq(ages[0])&target.n.gt(0)&target.alive.eq(1)].set_index(KEY)
    s=s.reindex(initial.index)
    revived=sum(any(v>0 for v in np.diff(r[np.isfinite(r)])) for r in s.to_numpy())
    assert not revived and s.notna().all().all(), "Endpoint audit of the selected cohort failed"
    assert np.allclose(interval(forecast(initial.n, f.a,f.b,len(ages)-1).mean(axis=0)),
                       [getattr(proj,k) for k in ['q1','q2','q3'][:len(ages)-1]])
    records.append(dict(study=f.study,climate=f.climate,rate_unit="week" if f.study=="sediment" else "month",
                        birth_effective=f.b*scale,loss_effective=f.a*scale,
                        pairs_n1=len(samples[0]),pairs_n2=len(samples[1]),freq_1to1=freq[0],freq_2to1=freq[1],
                        ratio=ratio,implied_one_line_extinction=ratio/(2-ratio) if 0<=ratio<=1 else np.nan,
                        unmodelled_shock_needed=(q.observed-q.predicted)/(1-q.predicted),
                        target_zero_then_alive=revived))
df=pd.DataFrame(records)
df.to_csv(OUT/"diagnostics.csv",index=False)
print(df.round(4).to_string(index=False))
