"""Compare co-occurrence with conditional independence, then audit held-out deaths."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from panels import OUT, WORK
from predict import project, CONTRASTS
from evaluate import get_risks

MARGIN = np.log(1.25)
NAMES = {
    'Mus musculus':['coat','movement','eyes'],
    'Plantago lanceolata':['leaves','rosettes','chlorophyll'],
    'Caenorhabditis elegans':['spontaneous movement','stimulated movement'],
}

def shape(p):
    p = np.asarray(p)
    if not (np.isfinite(p).all() and (p>0).all()):
        return 'unclear'
    return project(np.log(p[:,None]), MARGIN)

def support(g, groups):
    counts = g.groupby(['cell','band','a']).size().unstack('a',fill_value=0)
    if len(counts.columns) < 2:
        return None, 0
    c = counts.min(axis=1).unstack('band').reindex(columns=range(1,groups+1)).fillna(0)
    cap = c.min(axis=1)
    cap = cap[cap>=2]
    if cap.empty:
        return None,0
    n = counts.loc[cap.index].groupby('band').sum().min().min()
    return cap / cap.sum(), int(n)

def averages(g, w, cols, groups):
    rates = g.groupby(['cell','band'])[cols].mean()
    return np.einsum('c,cbv->bv',w.to_numpy(),
        rates.reindex(pd.MultiIndex.from_product([w.index,range(1,groups+1)])).to_numpy().reshape(len(w),groups,len(cols)))

def cond_deaths(b):
    # Compare like ages/environments, restricting both arms to shared support.
    tab = b.dropna(subset='y').groupby(['cell','band','combo']).y.agg(['size','sum'])
    n = tab['size'].unstack('combo',fill_value=0).reindex(columns=[False,True],fill_value=0)
    d = tab['sum'].unstack('combo',fill_value=0).reindex(columns=[False,True],fill_value=0)
    w = n.min(axis=1)
    keep = w>=2
    if not keep.any():
        return np.nan,np.nan,0
    rates = (d[keep]/n[keep]).mul(w[keep]/w[keep].sum(),axis=0).sum(axis=0)
    return rates[True], rates[False], int(keep.sum())

def bootstrap_joint(a,w,groups,seed):
    units, labels = pd.factorize(a.unit)
    idx = pd.Categorical(a.cell,categories=w.index).codes.astype(int)*groups+a.band.to_numpy(int)-1
    def sparse(v):
        return coo_matrix((v,(units,idx)),shape=(len(labels),len(w)*groups)).tocsr()
    n, d = sparse(np.ones(len(a))), sparse(a.combo.to_numpy(float))
    rng = np.random.default_rng(seed)
    samples=[]
    for batch in range(10):
        weight=rng.exponential(size=(80,len(labels)))
        nr=(n.T@weight.T).T.reshape(80,-1,groups)
        ds=(d.T@weight.T).T.reshape(80,-1,groups)
        samples.extend((ds/nr*w.to_numpy()[None,:,None]).sum(axis=1))
    return np.asarray(samples)

def main():
    dataset=pd.read_pickle(WORK/'panel.pkl')
    curves=[]; summary=[]; grades=[]; env_rows=[]
    for (region,sp), data in dataset.groupby(['region','species']):
        groups=int(data.band.max())
        m=int(data.m.iloc[0]); names=NAMES.get(sp,['short crown','culled wood'])
        for variant in (['main'] if region=='experiment' else ['main','county']):
            data=data.copy()
            data['cell']=data.strict if variant=='county' else data.env
            w, nmin=support(data,groups)
            key=dict(region=region,species=sp,variant=variant)
            if w is None or nmin<12:
                summary.append(dict(**key,support='none',min_per_band=nmin))
                continue
            level='main' if nmin>=25 else 'small'
            env_rows.extend(dict(**key,cell=cell,w=value) for cell,value in w.items())
            valid=data[data.cell.isin(w.index)]
            a,b=valid[valid.a].copy(),valid[~valid.a].copy()
            assert set(a.id).isdisjoint(b.id) and set(a.unit).isdisjoint(b.unit)
            scores={}
            for mask in range(1,2**m):
                bits=[i for i in range(m) if mask & (1<<i)]
                name=' + '.join(names[i] for i in bits)
                a['combo']=(a.z.astype(int)&mask)==mask
                b['combo']=(b.z.astype(int)&mask)==mask
                cols=[]
                for i in bits:
                    col=f'bit{i}'
                    a[col]=(a.z.astype(int)&(1<<i))>0
                    cols.append(col)
                # Product BEFORE environmental standardization.
                a['ind']=a.groupby(['cell','band'])[cols].transform('mean').prod(axis=1)
                eligible=~a.combo
                observed=a.end.notna()
                reached=(a.end.fillna(0).astype(int)&mask)==mask
                a['eligible']=eligible
                a['observed']=eligible & observed
                a['new']=eligible & observed & reached
                cols_out=['combo','ind','eligible','observed','new']
                freq=averages(a,w,cols_out,groups)
                joint,ind,base,seen,events=freq.T
                with np.errstate(divide='ignore',invalid='ignore'):
                    transition=events/seen
                    lower=events/base; upper=(events+base-seen)/base
                pred=shape(joint); alt=shape(ind)
                scores[mask]=(pred,alt,joint,ind)
                exposed=b[b.combo]
                p1,p0,ncells=cond_deaths(b)
                grades.append(dict(**key,mask=mask,combination=name,support=level,full=mask==2**m-1,
                      A_living_followup_with_combo=int((a.combo & a.end.notna()).sum()),
                      exposed_records=len(exposed),exposed_subjects=exposed.id.nunique(),
                      died=int(exposed.y.eq(1).sum()),survived=int(exposed.y.eq(0).sum()),
                      surviving_subjects=exposed.loc[exposed.y.eq(0),'id'].nunique(),
                      unknown=int(exposed.y.isna().sum()),matched_cells=ncells,
                      risk_with=p1,risk_without=p0,pred_joint=pred,pred_ind=alt,
                      transition_shape=shape(transition)))
                if mask==2**m-1:
                    boot=bootstrap_joint(a,w,groups,3729)
                    same=np.mean([shape(v)==pred for v in boot])
                    low,high=np.quantile(boot,[.025,.975],axis=0)
                for j in range(groups):
                    age=a[a.band.eq(j+1)]
                    be=exposed[exposed.band.eq(j+1)]
                    curves.append(dict(**key,mask=mask,combination=name,full=mask==2**m-1,
                        band=j+1,median_age=age.age.median(),nA=len(age),joint=joint[j],independent=ind[j],
                        raw_joint=int(age.combo.sum()),at_risk=int(age.eligible.sum()),
                        B_deaths_after_combo=int(be.y.eq(1).sum()), B_survivals_after_combo=int(be.y.eq(0).sum()),
                        B_unknown_after_combo=int(be.y.isna().sum()),
                        transitions_observed=int(age.observed.sum()),new_observed=int(age.new.sum()),
                        onset_given_followup=transition[j],endpoint_min=lower[j],endpoint_max=upper[j],
                        joint_low=low[j] if mask==2**m-1 else np.nan,
                        joint_high=high[j] if mask==2**m-1 else np.nan))
            obs,_=get_risks(b,w,groups,9317)
            risk=np.array([obs[f'risk{j}'] for j in range(1,groups+1)])
            pred,alt,joint,ind=scores[2**m-1]
            def error(v):
                if np.any(v<=0) or np.any(risk<=0) or not np.isfinite(risk).all():
                    return np.nan
                ix=CONTRASTS if groups==4 else [(0,1)]
                return np.mean([abs(np.log(v[j]/v[i])-np.log(risk[j]/risk[i])) for i,j in ix])
            summary.append(dict(**key,support=level,min_per_band=nmin,groups=groups,
                    env_cells=len(w),joint_class=pred,independent_class=alt,
                    transition_class=shape(transition),joint_resampling_agreement=same,
                    joint_error=error(joint),independent_error=error(ind),**obs))
    for name,rows in [('curves',curves),('tests',summary),('combinations',grades),('environment',env_rows)]:
        pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
    print(pd.DataFrame(summary).query("variant=='main' and support!='none'")[['region','species','support','joint_class','independent_class','obs','confirmed']].to_string(index=False))

if __name__=='__main__':main()
