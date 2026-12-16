from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,urllib.request,json,warnings,re
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
P.mkdir(exist_ok=True)
def read(k):
 n=k+'.RData';url,sha=json.loads((O/'sources.json').read_text())[n]
 if not (P/n).exists():urllib.request.urlretrieve(url,P/n)
 assert hashlib.sha256((P/n).read_bytes()).hexdigest()==sha
 if '--trusted-cache' in sys.argv:
  import pickle
  return pickle.load((P/(k+'.pkl')).open('rb'))
 import rdata
 with warnings.catch_warnings():
  warnings.simplefilter('ignore');return next(iter(rdata.read_rda(P/n).values()))
def calc(m,c,rec):
 if rec['MatrixSplit']!='Divided':return 'unsplit'
 u=np.array(m['matU'],float)
 if not np.isfinite(u).all() or u.min()<0 or u.sum(0).max()>1.001000001:return 'invalid U'
 rec['excess']=max(0.,u.sum(0).max()-1)
 u/=np.maximum(u.sum(0),1)
 active=c.MatrixClassOrganized.fillna('').to_numpy()=='active'
 f=np.array(m['matF'],float)
 goodF=np.isfinite(f).all() and f.min()>=0
 j=active & (f.sum(0)>0) if goodF else np.zeros(len(u),bool)
 rec['start']='fecund' if j.any() else 'active'
 if not j.any():j=active
 if not j.any():return 'no active'
 rec.update(dim=len(u),starts=int(j.sum()))
 # Structural features only. No column sums or measured death rates as inputs.
 edge=u>0
 rec.update(density=edge.mean(),loops=edge.diagonal().mean(),bidirectional=(edge&edge.T).mean(),fecund_share=j.mean())
 if rec['ProjectionInterval'] in ['1','1.0'] and rec['start']=='fecund':
  v=np.eye(len(u))[:,j];first=v.sum(0)-(u@v).sum(0)
  for _ in range(5):v=u@v
  mask=v.sum(0)>1e-14
  if mask.any():
   dif=100*(1-(u@v).sum(0)[mask]/v.sum(0)[mask]-first[mask])
   rec.update(pure_lo=dif.min(),pure_hi=dif.max())
 p=j/j.sum();r=np.maximum(0,1-u.sum(0));diff=r[:,None]-r[None,:]
 up=(u*diff.clip(0)).sum(0);down=(u*(-diff).clip(0)).sum(0)
 D=R=V=0.;surv=1.;curve=[]
 for t in range(6):
  q=float(p@r);rec['q'+str(t)]=100*q;curve.append(q)
  if t==5:break
  y=u@p;s=y.sum()
  if s<1e-14:return 'no survivors'
  D+=100*(p@up)/s;R+=100*(p@down)/s;V+=100*(p@(r-q)**2)/s
  p=y/s;surv*=s
 e=100*(curve[-1]-curve[0]);assert abs(e-D+R+V)<1e-7
 rec.update(D=D,R=R,V=V,S5=surv,delta=e,swing=100*np.ptp(curve),reversal=bool(max(np.diff(curve))>0.001 and min(np.diff(curve))< -0.001))
 return 'ok'
def rows(k):
 d=read(k)
 for i,(_,a) in enumerate(d['metadata'].iterrows()):
  if str(a.Kingdom)!=dict(plant='Plantae',animal='Animalia')[k]:continue
  name=(str(a.Genus)+' '+str(a.Species)).strip()
  w=name.lower().split()
  if len(w)==3 and w[0]==w[1]:w=w[1:]
  name=' '.join(w).capitalize()
  named=bool(re.fullmatch('[A-Z][a-z-]+ [a-z-]+',name)) and name.split()[-1] not in ['sp','spp','hybrid','unknown','x']
  b={col:str(a[col]) if pd.notna(a[col]) else '' for col in 'SpeciesAccepted Family Class Order OrganismType Authors YearPublication DOI_ISBN Journal MatrixSplit MatrixTreatment MatrixCaptivity MatrixSeasonal MatrixComposite MatrixCriteriaAge MatrixCriteriaSize MatrixCriteriaOntogeny MatrixPopulation ProjectionInterval'.split() if col in a}
  b.update(db=k,species=name,named=named,id=int(a.MatrixID))
  c=d['matrixClass'][i];assert int(c.MatrixID.iloc[0])==int(a.MatrixID)
  b['study']=(b['DOI_ISBN'] or ' '.join(b[x] for x in ['Authors','YearPublication','Journal'])).strip().lower().removeprefix('https://doi.org/').removeprefix('http://dx.doi.org/')
  b['status']=calc(d['mat'][i],c,b)
  yield b
def label(x,t=1):return 'up' if x>t else 'down' if x< -t else 'small'
if __name__=='__main__':
 t=pd.DataFrame([b for k in ['plant','animal'] for b in rows(k)])
 t['primary']=t.status.eq('ok')&pd.to_numeric(t.ProjectionInterval,errors='coerce').eq(1)&t.MatrixTreatment.eq('Unmanipulated')&t.MatrixCaptivity.eq('W')&t.MatrixSeasonal.eq('No')&t.start.eq('fecund')&t.MatrixCriteriaAge.eq('No')&t.MatrixComposite.isin(['Mean','Individual'])
 t.to_csv(O/'matrices.csv',index=False)
 print(pd.crosstab(t.db,t.status));print(t.loc[~t.named,'species'].unique())
 out=[]
 for (k,name),b in t.groupby(['db','species']):
  x=b[b.status=='ok'];p=b[b.primary]
  a=dict(db=k,species=name,named=b.named.iloc[0],family=b.Family.iloc[0],form=b.OrganismType.iloc[0],records=len(b),usable=len(x),annual=len(p),age_inputs=int(x.MatrixCriteriaAge.eq('Yes').sum()))
  for prefix,z in [('all_',x),('',p)]:
   if not len(z):continue
   g=z.groupby('study')[['delta','D','R','V','q0','q5','swing']].mean()
   for col,v in g.mean().items():a[prefix+col]=v
   a[prefix+'studies']=len(g);a[prefix+'trend']=label(g.delta.mean())
   a[prefix+'opposite']=int(z.delta.min() < -1 and z.delta.max()>1)
   a[prefix+'opposite_studies']=int(g.delta.min() < -1 and g.delta.max()>1)
   a[prefix+'min']=z.delta.min();a[prefix+'max']=z.delta.max()
  out.append(a)
 s=pd.DataFrame(out);s.to_csv(O/'species.csv',index=False)
 s=s[s.named];print(s.groupby('db').agg({'species':'size','usable':'sum','annual':'sum','opposite':'sum','all_opposite':'sum','opposite_studies':'sum'}))
 for col in ['trend','all_trend']:print(pd.crosstab(s.db,s[col].fillna('none')))

