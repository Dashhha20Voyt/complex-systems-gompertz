"""Separate test on the public four-center bone-marrow transplant cohort.

Time zero is transplantation, and the sole switch is observed platelet recovery.
The endpoint is all-cause death. Both training and evaluation stop at 100 days.
Leave a whole center out and require exact overlap on leukemia risk group and
methotrexate prophylaxis. No censoring precedes or occurs at day 100 here.
"""
import numpy as np
import pandas as pd
from check import ROOT, survival
from law import survival_from_rates


def run():
    d = pd.read_csv(ROOT/'bmt.csv')
    assert len(d)==137 and not (d.d1.eq(0)&d.t1.le(100)).any()
    assert (d.loc[d.dp.eq(1),'tp']<d.loc[d.dp.eq(1),'t1']).all()
    days = np.arange(1,101)
    rows, coeffs = [], []
    for center, target in d.groupby('z9'):
        donors = d.loc[d.z9 != center]
        p = np.zeros(100)
        base = np.zeros(100)
        known = np.zeros(100)
        n = 0
        for (group,proph), test in target.groupby(['group','z10']):
            train=donors.loc[(donors.group==group)&(donors.z10==proph)]
            if train.empty:
                continue
            follow = train.t1.clip(upper=100)
            rec = train.dp.eq(1)&train.tp.le(100)
            death = train.d1.eq(1)&train.t1.le(100)
            before = np.where(rec,train.tp,follow)
            after = follow-before
            a,b,c = rec.sum()/sum(before), (death&~rec).sum()/sum(before), (death&rec).sum()/sum(after)
            assert np.isfinite([a,b,c]).all() and min(a,b,c)>=0
            curve = survival_from_rates(days,a,b,c)
            p += len(test)*curve
            base += len(test)*survival(train.t1,days)
            known += len(test)*survival(test.t1,days)
            n += len(test)
            coeffs.append(dict(center=center,disease=group,prophylaxis=proph,train=len(train),
                               n=len(test),alpha=a,beta=b,gamma=c))
        p,base,known = p/n,base/n,known/n
        rows.append(dict(center=center,enrolled=len(target),n=n,observed100=known[-1],
                         constant100=p[-1],donor100=base[-1],constant_mae=np.mean(abs(p-known)),
                         donor_mae=np.mean(abs(base-known))))
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'recovery_centers.csv',index=False)
    pd.DataFrame(coeffs).to_csv(ROOT/'recovery_coefficients.csv',index=False)
    print(out.round(4).to_string(index=False))
    for m in ['constant_mae','donor_mae']:
        print(m,np.average(out[m],weights=out.n))


if __name__ == '__main__':
    run()
