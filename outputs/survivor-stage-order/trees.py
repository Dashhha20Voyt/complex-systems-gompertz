"""FIA three-census check, stratified by plot, species and both census dates."""
import hashlib
import numpy as np
import pandas as pd
from check import OUT, total, equal_known, pareto, assess_sign


def crown_state(cr, mist):
    return (cr>20).astype(int)+(cr>40).astype(int)+3*(mist>0).astype(int)


def build():
    a=pd.read_csv(OUT.parent/'multi-age/panel.csv.gz',dtype={'site':str,'tree':str})
    assert not a.tree.duplicated().any()
    sites=a.site.unique()
    folds={x:hashlib.sha256(x.encode()).digest()[0]%2 for x in sites}
    a['fold']=a.site.map(folds)
    a=a[a.CR.between(0,100) & a.MIST_CL_CD.between(0,6)].copy()
    a['src']=crown_state(a.CR,a.MIST_CL_CD)
    a['risk_age']=a.age+a.year1-a.year
    survived=a['first'].isin(['intact','break']) & a.CRb.between(0,100) & a.MIST_CL_CDb.between(0,6)
    a['measured']=survived
    a['entry']=crown_state(a.CRb,a.MIST_CL_CDb)
    a['low']=a.CRb.le(20).where(survived).astype(float)
    a['crown_next']=a.CRb.where(survived)
    a['death1']=a['first'].eq('dead').where(a['first']!='unknown').astype(float)
    risk=-np.tile([0.,1.,2.],2)
    struct=total(risk)
    rows=[]; flows=[]
    for (sp,state),g in a.groupby(['SPCD','state']):
        eligible=g[g.measured & ((g.risk_age<50)|(g.risk_age>=150))]
        for (fold,date),batch in eligible.groupby(['fold','year1']):
            reference=g[(g.fold!=fold) & (g.year1<=date)]
            assert set(batch.site).isdisjoint(reference.site)
            means=reference.groupby('src')[['low','crown_next','death1']].mean().reindex(range(6))
            dyn=means.low.to_numpy();rd=total(dyn)
            orders=dict(struct=struct,dynamic=rd,projection=total(-means.crown_next),donor=total(means.death1),
                        pareto=pareto(struct,rd,equal_known(risk),equal_known(dyn)))
            for (site,end),h in batch.groupby(['site','year2']):
                older=(h.risk_age>=150).astype(int)
                counts=np.array([np.bincount(h.loc[older==s,'entry'],minlength=6) for s in [0,1]])
                if counts.sum(axis=1).min()==0:
                    continue
                dead=np.array([(h.loc[older==s,'last']=='dead').sum() for s in [0,1]])
                lost=np.array([(h.loc[older==s,'last']=='unknown').sum() for s in [0,1]])
                meta=dict(sample='FIA',species=int(sp),state=state,site=site,year=date,end=end)
                assess_sign(counts,dead,lost,orders,meta,rows)
                flows.append(dict(**meta,train=len(reference),records=len(h),missing=lost.sum(),
                                  all_dynamic=bool(np.all(np.isfinite(dyn[counts.sum(axis=0)>0])))))
    pd.DataFrame(flows).to_csv(OUT/'tree_support.csv',index=False)
    pd.DataFrame(rows).to_csv(OUT/'tree_sign.csv',index=False)


def summarize():
    data=pd.concat([pd.read_csv(OUT/'flowering_sign.csv').assign(species='Erythranthe cardinalis'),
                    pd.read_csv(OUT/'tree_sign.csv')],ignore_index=True)
    rows=[]
    for (sp,k),g in data.groupby(['species','model']):
        cert=g.certificate.isin(['up','down'])
        det=g.observed.isin(['up','down'])
        good=g.certificate==g.observed
        rows.append(dict(species=sp,model=k,comparisons=len(g),directional=int(cert.sum()),coverage=cert.mean(),
                         matched=int((cert&det&good).sum()),opposite=int((cert&det&~good).sum()),
                         empirical_ties=int((cert&(g.observed=='zero')).sum()),unknown=int((cert&(g.observed=='unknown')).sum()),
                         invariant_risk_composition=int((g.certificate=='zero').sum())))
    pd.DataFrame(rows).to_csv(OUT/'sign_summary.csv',index=False)


if __name__=='__main__':
    build()
    summarize()
