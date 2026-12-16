import pandas as pd,numpy as np,zipfile,io,rdata,hashlib,sys,json,subprocess
from pathlib import Path
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
P.mkdir(exist_ok=True)
def get():
 h={}
 for name,url in json.loads((O/'urls.json').read_text()).items():
  f=P/name
  if not f.exists():subprocess.run(['curl','-fLsS','--retry','2',url,'-o',str(f)],check=True)
  h[name]=hashlib.sha256(f.read_bytes()).hexdigest()
 (O/'downloaded.json').write_text(json.dumps(h,indent=2))
def trees(k):
 p=pd.read_csv(P/(k+'_PLOT.zip'),dtype={'CN':str},usecols=['CN','MEASYEAR','MEASMON','REMPER','COUNTYCD','PLOT','UNITCD','ELEV']).set_index('CN')
 d=pd.read_csv(P/(k+'_TREE.zip'),dtype={x:str for x in ['CN','PREV_TRE_CN','PLT_CN']},usecols='CN PREV_TRE_CN PLT_CN INVYR STATUSCD SPCD TOTAGE CR DIA AGENTCD SUBP'.split())
 d=d.join(p,on='PLT_CN')
 keys=[d.PLT_CN,d.SUBP]
 mass=d.DIA.fillna(0).where(d.DIA.ge(5),0)**2
 live=mass.where(d.STATUSCD.eq(1),0)
 d['same']=live.groupby(keys+[d.SPCD]).transform('sum')-live
 d['other']=live.groupby(keys).transform('sum')-live-d.same
 d['dead0']=mass.where(d.STATUSCD.eq(2),0).groupby(keys).transform('sum')
 # Follow linked identifiers back to their first observed record.
 roots=dict(zip(d.CN,d.PREV_TRE_CN))
 def root(x):
  for i in range(40):
   a=roots.get(x)
   if pd.isna(a):return x
   x=a
  raise ValueError('cycle')
 b=d[(d.MEASYEAR>=2000)&(d.STATUSCD==1)&(d.TOTAGE>0)&(d.TOTAGE<999)&d.CR.between(1,100)].copy()
 s=b.merge(d[['PREV_TRE_CN','STATUSCD','REMPER','MEASYEAR','MEASMON','AGENTCD','CR']].dropna(subset=['PREV_TRE_CN']),left_on='CN',right_on='PREV_TRE_CN',suffixes=('','2'))
 s['dt']=s.REMPER2.fillna(s.MEASYEAR2-s.MEASYEAR+(s.MEASMON2-s.MEASMON).fillna(0)/12)
 s=s[s.dt.between(8,12)].copy()
 s['id']=s.CN.map(root);s['cluster']=k+'_'+s.UNITCD.astype(str)+'_'+s.COUNTYCD.astype(str)+'_'+s.PLOT.astype(str)
 print(k,'baseline',len(b),'linked eligible status counts',s.STATUSCD2.value_counts().to_dict(), 'duplicate links',s.CN.duplicated().sum())
 assert not s.CN.duplicated().any()
 s=s.sort_values('MEASYEAR')
 s['first']=~s[s.STATUSCD2.isin([1,2])].id.duplicated().reindex(s.index,fill_value=True)
 s['wide']=~s[s.STATUSCD2.isin([1,2,3])].id.duplicated().reindex(s.index,fill_value=True)
 return pd.DataFrame(dict(domain='tree',group=k,cluster=s.cluster,id=s.id,age=s.TOTAGE,dt=s.dt,x=-s.CR,y=(s.STATUSCD2!=1).astype(int),sp=s.SPCD,dia=s.DIA,first=s['first'],wide=s.wide,year=s.MEASYEAR,agent=s.AGENTCD2,nextCR=s.CR2,same=s.same,other=s.other,dead0=s.dead0,elev=s.ELEV,window=s.PLT_CN))
def mice():
 z=zipfile.ZipFile(P/'mouse12b.zip')
 d=rdata.read_rda(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('RData')))))['merged_dat']
 d=d.dropna(subset=['FI','age_assess','time2death','Mouse.ID']).copy()
 print('mouse ranges',d.time2death.min(),d.time2death.max(),d.FI.min(),d.FI.max())
 d=d[(d.time2death>=0)&(d.age_assess>0)].copy()
 d['id0']=d.data_type.astype(str)+'_'+d['Mouse.ID'].astype(str)
 print('mouse id conflicts',d.groupby('id0').age_death.nunique().gt(1).sum())
 return pd.DataFrame(dict(domain='mouse',group=d.data_type.astype(str),cluster=d.data_type.astype(str),id=d.id0,age=d.age_assess/365.25,dt=90/365.25,x=d.FI,y=(d.time2death<=90).astype(int),first=True,wide=True,sex=d.sex.astype(str),strain=d.strain.astype(str)))
def human(k):
 d=pd.read_sas(P/('DEMO'+k+'.xpt'))[['SEQN','RIDAGEYR','RIAGENDR','SDMVSTRA','SDMVPSU']]
 m=pd.read_sas(P/('MGX'+k+'.xpt'))[['SEQN','MGDCGSZ']]
 rows=[]
 for line in (P/(k+'.dat')).read_text().splitlines():
  if line[14]!='1':continue
  # The final two month fields may touch at three digits. Do not mix them.
  vals=line[39:].split()
  if len(vals)==1:vals=[vals[0][:3],vals[0][3:]]
  assert len(vals)==2
  a,b=[float(t) if t!='.' else np.nan for t in vals]
  assert np.isnan(b) or (0<=b<=120 and b<=a),(a,b)
  rows.append([int(line[:6]),1,int(line[15]),b])
 l=pd.DataFrame(rows,columns=['SEQN','ok','dead','months'])
 d=d.merge(m,validate='1:1').merge(l,validate='1:1')
 d=d[d.RIDAGEYR.between(40,79)&d.MGDCGSZ.notna()&(d.ok==1)&d.months.notna()&d.dead.isin([0,1])]
 print(k,'early censor',sum((d.dead==0)&(d.months<48)))
 d=d[(d.dead==1)|(d.months>=48)]
 return pd.DataFrame(dict(domain='human',group=k,cluster=k+'_'+d.SDMVSTRA.astype(str)+'_'+d.SDMVPSU.astype(str),id=d.SEQN.astype(str),age=d.RIDAGEYR,dt=4.,x=-d.MGDCGSZ,y=((d.dead==1)&(d.months<=48)).astype(int),first=True,wide=True,sex=d.RIAGENDR.astype(str)))
if __name__=='__main__':
 get();a=pd.concat([trees(k) for k in ['NV','UT','AZ']]+[mice(),human('G'),human('H')],ignore_index=True)
 print(a[a['first']].groupby(['domain','group']).agg(dict(id='nunique',y=['size','sum','mean'],age=['min','max'])))
 a.to_csv(P/'analysis12.csv',index=False)

