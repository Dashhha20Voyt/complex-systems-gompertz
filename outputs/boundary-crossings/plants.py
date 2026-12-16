"""Transfer of a small nonflowering state to individual and matrix plant data."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'early-site-transfer'))
import matrices


def plantago():
    root=OUT.parents[1]/'work/plantago-baden-source'
    raw=pd.read_csv(root/'PL_DEM.csv')
    visits=[]
    for k in range(3):
        x=raw[raw[f'ALIVE_{14+k}']==1]
        visits.append(pd.DataFrame(dict(site=x.PlotNum,id=x.fID,year=2014+k,
                        size=x[f'T{k}_Leaf_max'],flowers=x[f'T{k}_Infl_fr'],alive=x[f'ALIVE_{15+k}'])))
    all_rows=pd.concat(visits)
    assert not all_rows.duplicated(['site','id','year']).any()
    scored=[]; flow=[]
    for site,sub in all_rows.groupby('site'):
        donors=all_rows[(all_rows.site!=site)&(all_rows.year==2014)]
        cut=donors.loc[donors.flowers>0,'size'].median()
        def code(h):
            valid=h.dropna(subset=['size','flowers','alive']).copy()
            valid['B']=((valid['size']<=cut)&(valid.flowers==0)).astype(int)
            valid['dead']=1-valid.alive
            return valid
        train=code(donors)
        risks=train.groupby('B').dead.agg(['sum','size'])
        risk_by=(risks['sum']+.5)/(risks['size']+1)
        for year,future in sub[sub.year>2014].groupby('year'):
            h=code(future)
            h['pred_B']=h.B.map(risk_by)
            h['pred_flat']=(train.dead.sum()+.5)/(len(train)+1)
            h['cut']=cut
            assert h.pred_B.notna().all()
            flow.append(dict(site=site,year=year,start=len(future),included=len(h),cut=cut))
            scored.append(h)
    a=pd.concat(scored)
    pd.DataFrame(flow).to_csv(OUT/'plantago_flow.csv',index=False)
    age_data=pd.read_csv(root/'PL_TRA.csv')[['fID3T','Yr3TS','AgebT']].rename(columns={'fID3T':'id'})
    age_data['year']=2000+age_data.Yr3TS.str[1:3].astype(int)
    a=a.merge(age_data[['id','year','AgebT']],how='left',on=['id','year'],validate='1:1')
    a['loss_B']=(a.pred_B-a.dead)**2
    a['loss_flat']=(a.pred_flat-a.dead)**2
    rows=[]
    for keys in [[],['site','year'],['year']]:
        for gk,g in (a.groupby(keys) if keys else [((),a)]):
            r=dict(zip(keys,gk if isinstance(gk,tuple) else (gk,)))
            for b in [0,1]:
                v=g.loc[g.B==b,'dead']
                r.update({f'n{b}':len(v),f'd{b}':int(v.sum()),f'risk{b}':v.mean()})
            events=g[g.dead==1]
            rows.append(dict(**r,level='_'.join(keys) or 'all',n=len(g),events=len(events),
                             frac_B=g.B.mean(),capture=events.B.mean(),
                             brier_B=g.loss_B.mean(),brier_flat=g.loss_flat.mean()))
    pd.DataFrame(rows).to_csv(OUT/'plantago_risks.csv',index=False)
    bysite=a.groupby('site')[['loss_B','loss_flat']].sum()
    n=a.groupby('site').size().to_numpy()
    diff=(bysite.loss_B-bysite.loss_flat).to_numpy()
    idx=np.random.default_rng(7461).integers(len(n),size=(12000,len(n)))
    ci=np.quantile(diff[idx].sum(1)/n[idx].sum(1),[.025,.975])
    known=a[a.AgebT.ge(1)].copy()
    known['older']=known.AgebT>2
    ag=[]
    for b,g in known.groupby('B'):
        cell=g.groupby(['site','year','older']).dead.agg(['size','sum']).unstack().dropna()
        ny,no=cell['size'][False],cell['size'][True]
        w=ny*no/(ny+no)
        d=cell['sum'][True]/no-cell['sum'][False]/ny
        ag.append(dict(B=b,records_with_age=len(g),paired_cells=len(w),difference=(w*d).sum()/w.sum()))
    pd.DataFrame(ag).to_csv(OUT/'plantago_age.csv',index=False)
    print('Plantago loss difference and descriptive site CI:',diff.sum()/n.sum(),ci)


def compadre():
    table=pd.read_csv(OUT.parent/'early-site-transfer/matrix_sites.csv')
    db={r['id']:r for r in matrices.load('plant')}
    # Explicit labels; adult test domain. No flowering status assigned from size alone.
    states={'Geum rivale':(2,[3,4]),'Trollius europaeus':(1,[2,3,4,5]),'Mimulus lewisii':(1,[2,3])}
    out=[]
    for r in table[table.species.isin(states)].itertuples():
        b,others=states[r.species]
        for mid in r.test_ids.split('|'):
            m=db[int(mid)];d=np.clip(m['d'],0.,1.)
            z=d[others]
            rec=dict(species=r.species,site=r.site,year=m['year'],matrix=mid,B_name=m['stages'][b],
                     valid=np.isfinite(d[[b,*others]]).all())
            if rec['valid']:
                rec.update(p_plus=d[b],p_minus_low=min(z),p_minus_high=max(z),
                           order='strictly_higher' if d[b]>max(z)+1e-10 else
                           'strictly_lower' if d[b]<min(z)-1e-10 else
                           'all_equal' if max(abs(d[b]-z))<1e-10 else 'touches_or_overlaps')
            out.append(rec)
    pd.DataFrame(out).to_csv(OUT/'compadre_risks.csv',index=False)


if __name__=='__main__':
    plantago()
    compadre()
