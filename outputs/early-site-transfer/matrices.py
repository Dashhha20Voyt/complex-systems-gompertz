import sys
import pickle
import re
import numpy as np
import pandas as pd
from common import OUT,ROOT,forecast

NAMES={'Geum rivale','Actaea spicata','Asplenium adulterinum','Asplenium cuneifolium','Astragalus scaphoides','Plantago media','Mimulus cardinalis','Mimulus lewisii','Linum flavum','Linum tenuifolium','Trillium grandiflorum','Orchis purpurea','Dracocephalum austriacum','Trollius europaeus','Paramuricea clavata'}

def habitat(sp,site,observations):
    if sp.startswith('Asplenium '):return site.split()[0].lower()
    if sp=='Orchis purpurea':return 'open' if 'light' in site.lower() else 'shade' if 'shaded' in site.lower() else site
    if sp=='Actaea spicata' and pd.notna(observations):return str(observations).lower().strip()
    return 'unrecorded'

def parts(u):
    good=np.isfinite(u).all(axis=0)&(u>=0).all(axis=0)&(u.sum(axis=0)<=1.001+1e-12)
    u=u.copy();u[:,~good]=np.nan
    u/=np.maximum(u.sum(axis=0),1)
    surv=u.sum(axis=0);p=np.divide(u,surv,out=np.full_like(u,np.nan),where=surv>1e-12)
    return u,p,1-surv

def load(db):
    sys.path.insert(0,str(ROOT/'work/g7modules'))
    with (ROOT/f'work/g7src/{db}.pkl').open('rb') as h:raw=pickle.load(h)
    m=raw['metadata']
    mask=m.SpeciesAccepted.isin(NAMES)
    for k,v in dict(MatrixCaptivity='W',MatrixComposite='Individual',MatrixTreatment='Unmanipulated',MatrixCriteriaSize='Yes',MatrixCriteriaAge='No',MatrixSeasonal='No',MatrixSplit='Divided').items():mask &=m[k].eq(v)
    mask &=pd.to_numeric(m.ProjectionInterval,errors='coerce').eq(1)
    records=[]
    for i in np.flatnonzero(mask.fillna(False).to_numpy(dtype=bool)):
        r=m.iloc[i]
        if any(pd.isna(x) for x in [r.MatrixPopulation,r.Ecoregion,r.Country,r.DOI_ISBN]):continue
        site=str(r.MatrixPopulation).strip()
        if ';' in site or site.lower() in {'pooled','all','unknown'}:continue
        try:year=int(r.MatrixStartYear);end=int(r.MatrixEndYear)
        except (ValueError,TypeError):continue
        if end!=year+1:continue
        mc=raw['matrixClass'][i];mat=raw['mat'][i];f=np.asarray(mat['matF'],float)
        u,p,d=parts(np.asarray(mat['matU'],float))
        reproductive=(mc.MatrixClassOrganized.to_numpy()=='active')&(f.sum(0)>0)
        locality=re.sub(r'\s+\([A-Z]+\d+\)$','',site)
        records.append(dict(db=db,species=r.SpeciesAccepted,study=str(r.DOI_ISBN),sex=r.StudiedSex,country=r.Country,eco=r.Ecoregion,habitat=habitat(r.SpeciesAccepted,site,r.Observations),site=site,locality=locality,year=year,id=int(r.MatrixID),stages=tuple(mc.MatrixClassAuthor.astype(str)),u=u,p=p,d=d,reproductive=reproductive))
    return records

def target(w,first,second):
    use=w>1e-12
    if not np.isfinite(first.u[:,use]).all():return
    mass=first.u[:,use]@w[use];S=mass.sum()
    if S<=1e-12:return
    nxt=mass/S;dst=nxt>1e-12
    if not np.isfinite(second.d[dst]).all():return
    q0=1-S;q1=second.d[dst]@nxt[dst]
    stage=np.nan
    if np.isfinite(second.d[use]).all():
        stage=q1-second.d[use]@w[use]
    return q0,q1,stage

def run():
    data=pd.DataFrame(load('plant')+load('animal'))
    rows=[];skips=[]
    grouping=['db','species','study','sex','country','eco','habitat','stages']
    for _,g in data.groupby(grouping,dropna=False):
        for site,h in g.groupby('site'):
            byyear={y:v.iloc[0] for y,v in h.groupby('year') if len(v)==1}
            candidates=[y for y in sorted(byyear) if y+1 in byyear and y+2 in byyear]
            started=False
            for year in candidates:
                first=byyear[year]; donors=g[(g.year==year)&(g.locality!=first.locality)]
                donors=donors[~donors.site.duplicated(keep=False)]
                if donors.empty:continue
                started=True
                meta={k:first[k] for k in ['db','species','study','site','country','eco','habitat','year']}
                def log(reason):skips.append(dict(**meta,reason=reason))
                if not first.reproductive.any():log('no active reproductive start');break
                w=first.reproductive.astype(float)/first.reproductive.sum()
                # Strict common set of donors with valid hazards for relevant columns;
                # missing risks propagate instead of being filled from the target.
                D=np.mean(np.stack(donors.d),axis=0)
                Pu=np.mean(np.stack(donors.u),axis=0)
                _,Pd,_=parts(Pu)
                local=forecast(w,first.p,D);external=forecast(w,Pd,D)
                check=target(w,byyear[year+1],byyear[year+2])
                if check is None:log('invalid needed future column or no survivors');break
                if not np.isfinite([local,external]).all():log('undefined early stage transition or independent risk');break
                q0,q1,stage=check
                record=dict(**meta,start_id=first.id,donor_ids='|'.join(donors.id.astype(str)),donor_sites='|'.join(donors.site),test_ids=f'{byyear[year+1].id}|{byyear[year+2].id}',stages=' | '.join(first.stages),start=' | '.join(x for x,k in zip(first.stages,w) if k>0),local=local,external=external,selection=forecast(w,np.eye(len(w)),D),zero=0.,q0=q0,q1=q1,observed=q1-q0,stage_component=stage,period_component=q1-q0-stage,all_columns_valid=all(np.isfinite(v).all() for v in [first.u,byyear[year+1].u,byyear[year+2].u,*donors.u]))
                assert first.id not in set(donors.id)
                assert set(donors.id).isdisjoint({byyear[year+1].id,byyear[year+2].id})
                if first.species=='Geum rivale':
                    # The site-specific cut between small and large vegetative adults need not agree.
                    # Bound outside-stage mortality for each early move to a vegetative adult.
                    idx=[i for i,name in enumerate(first.stages) if 'vegetative' in name.lower()]
                    assert len(idx)==2 and len(np.flatnonzero(w))==1
                    bands=[]
                    for val in [min(D[idx]),max(D[idx])]:
                        d=D.copy();d[idx]=val;bands.append(forecast(w,first.p,d))
                    record.update(coarse_low=min(bands),coarse_high=max(bands))
                rows.append(record);break
            if not started:skips.append(dict(species=g.species.iloc[0],site=site,reason='no three contiguous years with matched early donor in group'))
    frame=pd.DataFrame(rows)
    assert not frame.duplicated(['species','site']).any()
    frame.to_csv(OUT/'matrix_sites.csv',index=False)
    pd.DataFrame(skips).to_csv(OUT/'matrix_exclusions.csv',index=False)
    return frame

if __name__=='__main__':
    r=run();print(r.groupby('species').size().to_string())
    print(r[r.species=='Geum rivale'][['site','local','external','q0','q1','coarse_low','coarse_high']].to_string(index=False))
