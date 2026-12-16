"""Duke: known birthdays and first recorded parturition. Female, captive-born at Duke."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

CACHE=Path(__file__).resolve().parents[2]/'work/family-traits'
# Table 1, Zehr et al. Generic hybrid/"unidentified" entries excluded.
TAXA={
    'CMED':('Cheirogaleus medius','Cheirogaleidae'),'MMUR':('Microcebus murinus','Cheirogaleidae'),'MZAZ':('Mirza zaza','Cheirogaleidae'),
    'DMAD':('Daubentonia madagascariensis','Daubentoniidae'),'PCOQ':('Propithecus coquereli','Indriidae'),
    'GMOH':('Galago moholi','Galagidae'),'OGG':('Otolemur garnettii','Galagidae'),
    'LTAR':('Loris tardigradus','Lorisidae'),'NPYG':('Nycticebus pygmaeus','Lorisidae'),'NCOU':('Nycticebus coucang','Lorisidae'),'PPOT':('Perodicticus potto','Lorisidae'),
    'HGG':('Hapalemur griseus','Lemuridae'),'LCAT':('Lemur catta','Lemuridae'),'VRUB':('Varecia rubra','Lemuridae'),'VVV':('Varecia variegata','Lemuridae'),
    **{k:('Eulemur '+v,'Lemuridae') for k,v in {'EALB':'albifrons','ECOL':'collaris','ECOR':'coronatus','EFLA':'flavifrons','EFUL':'fulvus','EMAC':'macaco','EMON':'mongoz','ERUB':'rubriventer','ERUF':'rufus','ESAN':'sanfordi'}.items()}
}

def duke(chronological=False):
    kwargs=dict(encoding='latin1',low_memory=False)
    a=pd.read_csv(next(CACHE.glob('DataRecord_2*')),dtype={'DLC_ID':str,'Dam_ID':str},**kwargs)
    w=pd.read_csv(next(CACHE.glob('DataRecord_3*')),dtype={'DLC_ID':str},**kwargs)
    for d in [a,w]:d['id']=d.DLC_ID.str.strip().str.lstrip('0')
    assert a.id.is_unique
    a['dob']=pd.to_datetime(a.DOB,format='%d%b%Y',errors='coerce')
    first=a[a.Estimated_DOB.isna()&a.Birth_Institution.eq('Duke Lemur Center')].groupby(a.Dam_ID.str.strip().str.lstrip('0')).dob.min()
    a=a[a.Birth_Institution.eq('Duke Lemur Center')&a.Estimated_DOB.isna()&a.Hybrid.eq('N')&a.Sex.eq('F')&a.Taxon.isin(TAXA)].copy().set_index('id')
    a['anchor']=first.reindex(a.index)
    a['end']=a.AgeMax_LiveOrDead_y-(a.anchor-a.dob).dt.days/365.25
    a=a[a.end.gt(0)].copy()
    if chronological:
        # Already parous and alive at enrolment, ascertained from information at age five.
        a=a[((a.anchor-a.dob).dt.days/365.25).le(5)&a.AgeMax_LiveOrDead_y.gt(5)].copy()
        a['end']=a.AgeMax_LiveOrDead_y-5
    a['event']=a.DOD.notna()
    a['split']=['trait' if int(hashlib.sha256(('DLC-family:'+i).encode()).hexdigest(),16)%2==0 else 'test' for i in a.index]
    h=w[w.Preg_Status.eq('NP')&w.Weight_g.gt(0)].join(a[a.split=='trait'][['anchor']],on='id',how='inner').copy()
    h['u']=(pd.to_datetime(h.Weight_Date,format='%d%b%Y',errors='coerce')-h.anchor).dt.days/365.25
    h=h[h.u.between(0,3,inclusive='left')].copy()
    h['later']=h.u.ge(1)
    v=h.groupby(['Taxon','id','later']).Weight_g.median().unstack()
    v['change']=np.log(v[True]/v[False])
    v=v.dropna(subset=['change'])
    traits=v.groupby('Taxon').change.agg(['median','size'])
    results=[]
    for taxon,g in a[a.split=='test'].groupby('Taxon'):
        if taxon not in traits.index or traits.loc[taxon,'size']<3 or len(g)<5 or g.end.gt(3).sum()<3:continue
        q=[];deaths=[];exposure=[]
        for left in [0,3]:
            years=np.clip(g.end-left,0,3).sum()
            died=(g.event & g.end.gt(left)&g.end.le(left+3)).sum()
            exposure.append(years);deaths.append(int(died))
            q.append(-np.expm1(-died/years))
        sp,fam=TAXA[taxon]
        results.append(dict(species=sp,family=fam,environment='Duke captive-born',study='DLC',qs=np.array(q),growth=traits.loc[taxon,'median'],n_trait=int(traits.loc[taxon,'size']),n_young=len(g),n_old=int(g.end.gt(3).sum()),deaths_early=deaths[0],deaths_late=deaths[1],years_early=exposure[0],years_late=exposure[1]))
    return pd.DataFrame(results)
