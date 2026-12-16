from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,subprocess,json
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
P.mkdir(exist_ok=True)
train=['AZ','UT','NV'];test=['NM','CO','ID','WY']
def extract(k):
 p=pd.read_csv(P/(k+'_PLOT.zip'),dtype={'CN':str},usecols=['CN','MEASYEAR','MEASMON','REMPER','COUNTYCD','PLOT','UNITCD','ELEV']).set_index('CN')
 d=pd.read_csv(P/(k+'_TREE.zip'),dtype={x:str for x in ['CN','PREV_TRE_CN','PLT_CN']},usecols='CN PREV_TRE_CN PLT_CN STATUSCD SPCD TOTAGE CR DIA AGENTCD'.split()).join(p,on='PLT_CN')
 roots=dict(zip(d.CN,d.PREV_TRE_CN))
 def root(x):
  for i in range(40):
   a=roots.get(x)
   if pd.isna(a):return x
   x=a
  raise ValueError('cycle')
 b=d[(d.MEASYEAR>=2000)&(d.STATUSCD==1)&(d.TOTAGE>0)&(d.TOTAGE<999)&d.CR.between(1,100)]
 s=b.merge(d[['PREV_TRE_CN','STATUSCD','REMPER','MEASYEAR','MEASMON','AGENTCD']].dropna(subset=['PREV_TRE_CN']),left_on='CN',right_on='PREV_TRE_CN',suffixes=('','2'))
 s['dt']=s.REMPER2.fillna(s.MEASYEAR2-s.MEASYEAR+(s.MEASMON2-s.MEASMON).fillna(0)/12)
 s=s[s.dt.between(8,12)&s.STATUSCD2.isin([1,2])].copy()
 assert not s.CN.duplicated().any()
 s['id']=s.CN.map(root);s=s.sort_values('MEASYEAR').drop_duplicates('id')
 n=len(s);s=s.merge(pd.read_csv(O/'traits.csv'),left_on='SPCD',right_on='sp',validate='m:1')
 n0=len(s);s=s[s.DIA.gt(0)&s.ELEV.notna()].copy()
 print(k,'all',n,'trait match',n0,'usable',len(s),'years',s.MEASYEAR.min(),s.MEASYEAR.max(),flush=True)
 s['state']=k;s['plot']=k+'_'+s.UNITCD.astype(str)+'_'+s.COUNTYCD.astype(str)+'_'+s.PLOT.astype(str)
 s['y']=s.STATUSCD2.eq(2).astype(int);s['cause']=s.AGENTCD2.where(s.y.eq(1),0).fillna(70)
 s['window']=s.PLT_CN;return s['state plot window sp species stem root TOTAGE DIA CR ELEV dt y cause'.split()]
if __name__=='__main__':
 h={}
 for k in train+test:
  for what in ['TREE','PLOT']:
   n=k+'_'+what+'.zip';u='https://apps.fs.usda.gov/fia/datamart/CSV/'+n;f=P/n
   if not f.exists():subprocess.run(['curl','-fLsS','--retry','2',u,'-o',str(f)],check=True)
   h[n]=[u,hashlib.sha256(f.read_bytes()).hexdigest()]
 (O/'downloaded.json').write_text(json.dumps(h,indent=2))
 d=pd.concat([extract(k) for k in train+test],ignore_index=True);d.to_csv(P/'fia13.csv',index=False)
 print(pd.crosstab(d.species,d.state))


