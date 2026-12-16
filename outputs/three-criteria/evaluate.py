"""Score the frozen forecasts against deaths in held-out subjects or forest plots."""
import hashlib,json
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from predict import OUT,WORK,CONTRASTS,project

def assess(tag,lo,hi,margin):
    if not np.isfinite(np.r_[lo,hi]).all():return 'unclear'
    if len(lo)==1:
        if lo[0]>margin:return 'two_up'
        if hi[0]<-margin:return 'two_down'
        if lo[0]>=-margin and hi[0]<=margin:return 'two_flat'
        return 'unclear'
    eq=(lo>=-margin)&(hi<=margin)
    if tag=='constant' and eq.all():return tag
    if tag=='plateau' and lo[0]>margin and eq[[1,2,4]].all():return tag
    if tag=='rising' and np.all(lo[[3,4]]>margin) and np.all(lo[:3]>-margin):return tag
    if tag=='declining' and np.all(hi[[3,4]]<-margin) and np.all(hi[:3]<margin):return tag
    return 'unclear'

def get_risks(g,ws,groups,seed):
    cell=pd.Categorical(g.cell,categories=ws.index).codes.astype(np.int64)
    band=g.band.to_numpy(int)-1
    ix=cell*groups+band
    unit,names=pd.factorize(g.unit)
    y=g.y.to_numpy()
    present=np.isfinite(y)
    shape=(len(names),len(ws)*groups)
    def counts(values):
        return coo_matrix((values,(unit,ix)),shape=shape).tocsr()
    allrec=counts(np.ones(len(g)))
    size=counts(present.astype(float)); deaths=counts(np.nan_to_num(y))
    def as_cells(matrix):
        return np.asarray(matrix.sum(axis=0)).reshape(-1,groups)
    n,d,orig=map(as_cells,(size,deaths,allrec))
    w=ws.to_numpy()
    risk=(d/n*w[:,None]).sum(axis=0) if n.min()>0 else np.full(groups,np.nan)
    lb=(d/orig*w[:,None]).sum(axis=0)
    ub=((d+orig-n)/orig*w[:,None]).sum(axis=0)
    result=dict(B_subjects=g.id.nunique(),B_units=g.unit.nunique(),B_records=len(g),B_known=int(n.sum()),deaths=int(d.sum()),
                obs='unknown',confirmed='unclear',complete_cells=bool(n.min()>0))
    pairs=CONTRASTS if groups==4 else [(0,1)]
    for k in range(groups):
        result.update({f'risk{k+1}':risk[k],f'known{k+1}':int(n[:,k].sum()),f'deaths{k+1}':int(d[:,k].sum()),
                       f'worst_low{k+1}':lb[k],f'worst_high{k+1}':ub[k]})
    if not np.isfinite(risk).all() or np.any(risk<=0):return result,[]
    margin=np.log(1.25)
    result['obs']=project(np.log(risk)[:,None],margin)
    rng=np.random.default_rng(seed)
    boots=[]
    for _ in range(20):
        mult=rng.exponential(size=(150,len(names)))
        nr=(size.T@mult.T).T.reshape(150,-1,groups)
        ds=(deaths.T@mult.T).T.reshape(150,-1,groups)
        boots.append(((ds/nr)*w[None,:,None]).sum(axis=1))
    with np.errstate(divide='ignore'):
        mat=np.log(np.concatenate(boots))
    rr=np.array([mat[:,j]-mat[:,i] for i,j in pairs])
    lo,hi=np.quantile(rr,[.005,.995],axis=1)
    if d.sum(axis=0).min()>=5 and len(names)>=10:
        result['confirmed']=assess(result['obs'],lo,hi,margin)
    i,j=pairs[-2] if groups==4 else pairs[0]
    idx=pairs.index((i,j))
    result.update(RR=risk[j]/risk[i],RRlo=np.exp(lo[idx]),RRhi=np.exp(hi[idx]),
                  RR_missing_min=lb[j]/ub[i],RR_missing_max=ub[j]/lb[i])
    tags=[dict(contrast=f'{i+1}-{j+1}',RR=risk[j]/risk[i],lo=np.exp(l),hi=np.exp(h)) for (i,j),l,h in zip(pairs,lo,hi)]
    return result,tags

def main():
    frozen=json.loads((OUT/'freeze.json').read_text())
    for n,h in frozen.items():
        assert hashlib.sha256((OUT/(n+'.csv')).read_bytes()).hexdigest()==h
    pred=pd.read_csv(OUT/'predictions.csv')
    env=pd.read_csv(OUT/'environment.csv')
    f=pd.read_csv(WORK/'features.csv').query('not a')
    z=f.merge(pd.read_csv(WORK/'outcomes.csv'),on='row',validate='one_to_one')
    assert len(z)==len(f)
    results=[];bands=[]
    for r in pred.itertuples():
        metrics={};unc=[]
        if r.supported:
            w=env[(env.variant==r.variant)&(env.species==r.species)].set_index('cell').w
            g=z[z.species.eq(r.species)].copy()
            g['cell']=g.strict if r.variant=='county' else g.env
            g=g[g.cell.isin(w.index)]
            if r.variant=='tight_time':g=g[g.dt.between(9.5,10.5)]
            metrics,unc=get_risks(g,w,r.groups,4191)
        keys=dict(variant=r.variant,species=r.species)
        results.append({**keys,**metrics})
        bands.extend({**keys,**t} for t in unc)
    res=pred.merge(pd.DataFrame(results),on=['variant','species'],validate='one_to_one')
    res.to_csv(OUT/'comparison.csv',index=False)
    pd.DataFrame(bands).to_csv(OUT/'risk_ratios.csv',index=False)
    print(res[res.variant.eq('primary')|res.species.isin(['Mus musculus','Caenorhabditis elegans','Plantago lanceolata'])][
        ['variant','species','full','all_bad','obs','confirmed','RR','RRlo','RRhi','B_known','B_records']].round(3).to_string(index=False))

if __name__=='__main__':main()
