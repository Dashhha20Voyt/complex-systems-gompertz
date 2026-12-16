"""Reproduce the two retrospective tests. Python 3, numpy, scipy, pandas."""
from pathlib import Path
import io,sys,hashlib,zipfile,urllib.request,itertools
import numpy as np,pandas as pd
from scipy.stats import beta
out=Path(__file__).resolve().parent
raw=Path(sys.argv[1]) if len(sys.argv)>1 else out/'raw'
raw.mkdir(exist_ok=True,parents=True)
def source(name,url,digest):
    p=raw/name
    if not p.exists():
        p.write_bytes(urllib.request.urlopen(url,timeout=100).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest, name
    z=zipfile.ZipFile(p)
    def get(f):
        names=[n for n in z.namelist() if n.endswith('/'+f+'.csv') and not n.startswith('__')]
        assert len(names)==1
        return pd.read_csv(io.BytesIO(z.read(names[0])),encoding='latin1')
    return get
c=source('GCB_ACG_Mortality_2020.zip','https://zenodo.org/records/4991957/files/GCB_ACG_Mortality_2020.zip','cb1c4f28de8aaec8c8c4b1eca498eace1c2c8c847dd443bd5314d42a70d6e4ae')
a=source('amazon18.zip','https://forestplots.net/upload/data-packages/tavares-et-al-2023/Data_package_Tavares_et_al_2023.zip','46ca6780e609b7e93fffe041362483482502dbcc203e06a22100e0a1abd6fd87')
tr=c('traits_database').dropna(subset=['HSM_MPa']).set_index('species')
ind=c('ENSO_mortbyIND')
s=tr.join(ind.groupby('species').mort.agg(['sum','size']))
s['q']=s['sum']/s['size']
assert s.index.is_unique and (s.n==s['size']).all() and np.allclose(s.q*100,s.mrate100)
assert np.allclose(s.HSM_MPa,s.TLP_MPa-s.P50_MPa)
s['name']=s.genus+' '+s.specific_epithet
# More negative TLP represents later protection at fixed P50. Signs are fixed.
s=s.assign(M=-s.HSM_MPa,P=s.P50_MPa,T=-s.TLP_MPa,W=-s.WD_gcm3)
yr=c('Species_mortality2009_2017')
assert not yr.duplicated(['year','species']).any() and np.allclose(yr.mrate,yr.n_dead/yr.n)
def totals(x):
    return x.groupby('year')[['n','n_dead']].sum()
totals(yr).join(totals(c('mortality_p_year')),rsuffix='_plot').to_csv(out/'denominators.csv')
for k,l,h in [('base',2009,2014),('dry',2015,2016),('early',2009,2013)]+[(str(j),j,j) for j in range(2009,2018)]:
    v=yr[yr.year.between(l,h)].groupby('species')[['n','n_dead']].sum()
    s=s.join(v.add_prefix(k+'_'))
    s[k]=s[k+'_n_dead']/s[k+'_n']
s['change']=s.dry-s.base
s['change13']=s.dry-s.early
f=a('Plot_data_TAVARES_et_al_2023').set_index('Site')
clusters=a('Hydraulic_traits_dataset_TAVARES_et_al_2023')[['Site','Cluster']].drop_duplicates().set_index('Site')
f=f.join(clusters,validate='1:1')
f=f.assign(M=-f.HSM_p50,P=f.p50,T=-f.Psi_min,W=-f.wd_b,H88=-f.HSM_p88,q=f.Instant_Annual_Stem_Mort,P88=f.p88)
assert not f[['M','P','T','W','H88','P88','q','Cluster']].isna().any().any()
rng=np.random.default_rng(1809)
results=[]
def scores(x,y):
    i,j=np.triu_indices(len(y),1)
    return (np.sign(np.round(x[i]-x[j],11))*np.sign(np.round(y[i]-y[j],11))[:,None]+1)/2
def test(g,d,y,amazon=False,cluster=False):
    names=['M','P','T','W']+(['H88','P88'] if amazon else [])
    d=d.dropna(subset=names+[y])
    if len(d)<3:return
    x=d[names].to_numpy()
    values=d[y].to_numpy()
    b=scores(x,values)
    i,j=np.triu_indices(len(d),1)
    codes=pd.factorize(d.Cluster)[0] if cluster else np.arange(len(d))
    m=codes.max()+1
    w=rng.multinomial(m,np.ones(m)/m,size=20000)[:,codes]
    weights=(w[:,i]*w[:,j]).astype(float)
    weights=weights[weights.sum(1)>0]
    bs=weights@b/weights.sum(1)[:,None]
    omit=np.array([b[(codes[i]!=k)&(codes[j]!=k)].mean(0) for k in range(m)])
    for k,n in enumerate(names):
        l,u=np.quantile(bs[:,k],[.025,.975])
        dl,du=np.quantile(bs[:,0]-bs[:,k],[.025,.975])
        results.append(dict(sample=g,score=n,n=len(d),pairs=len(i),correct=sum(b[:,k]==1),
            ties=sum(b[:,k]==.5),C=b[:,k].mean(),lo=l,hi=u,M_minus=b[:,0].mean()-b[:,k].mean(),
            diff_lo=dl,diff_hi=du,omit_lo=omit[:,k].min(),omit_hi=omit[:,k].max()))
test('CR',s,'q')
test('CR25',s[s.n>=25],'q')
p=s.dropna(subset=['dry','base'])
for k in ['base','dry','change','change13','2015','2016','2017']:
    test(k,p,k)
test('change25',p[(p.base_n>=25)&(p.dry_n>=25)],'change')
test('all8_change',p.dropna(subset=list(map(str,range(2009,2017)))),'change')
test('Amazon',f,'q',True,True)
test('regional',f.groupby('Cluster')[['M','P','T','W','H88','P88','q']].mean(),'q',True)
pd.DataFrame(results).to_csv(out/'scores.csv',index=False)
# Simultaneous two-sided Clopper-Pearson. Union bound over all species.
alpha=.05/(2*len(s))
s['lo']=np.where(s['sum']==0,0,beta.ppf(alpha,s['sum'],s.n-s['sum']+1))
s['hi']=np.where(s['sum']==s.n,1,beta.ppf(1-alpha,s['sum']+1,s.n-s['sum']))
def inversions(d,y,interval=False):
    rows=[]
    for i,j in itertools.permutations(d.index,2):
        u,v=d.loc[i],d.loc[j]
        gap=u.M-v.M
        if gap>=-1e-10 and u[y]<v[y]-1e-10:
            rows.append(dict(smaller_margin=i,larger_margin=j,gap_MPa=gap,
                risk1=u[y],risk2=v[y],separated=int(u.hi<v.lo) if interval else np.nan))
    return pd.DataFrame(rows).sort_values('gap_MPa',ascending=False)
inversions(s,'q',True).to_csv(out/'cr_inversions.csv',index=False)
inversions(f,'q').to_csv(out/'am_inversions.csv',index=False)
s[['name','n','sum','q','lo','hi','HSM_MPa','P50_MPa','TLP_MPa','base_n','base_n_dead','dry_n','dry_n_dead','base','dry','change']].to_csv(out/'species.csv')
f[['Cluster','Census_L','HSM_p50','HSM_p88','p50','Psi_min','q']].to_csv(out/'sites.csv')
print('CR',len(s),s.n.sum(),s['sum'].sum(),'paired',len(p),p[['base_n','base_n_dead','dry_n','dry_n_dead']].sum().to_dict())
print(pd.DataFrame(results).query("score=='M' or sample in ['CR','Amazon']").round(3).to_string(index=False))

