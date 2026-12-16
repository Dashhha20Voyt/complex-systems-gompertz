from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,urllib.request,zipfile,xml.etree.ElementTree as ET,json,warnings,itertools
O=Path(__file__).resolve().parent
P=Path(sys.argv[1]) if len(sys.argv)>1 else O/'inputs'
P.mkdir(exist_ok=True)
urls={k+'.RData':'https://compadredb.org/Data/Download/'+v+'.RData' for k,v in [('plant','COMPADRE_v.6.26.3.0'),('animal','COMADRE_v.4.26.4.0')]}
urls.update({'trait'+i:'https://pladias.ibot.cas.cz/public/traits/downloadTraitData/feature/'+i+'/lang/en' for i in ['205','206']})
rng=np.random.default_rng(814)
def trait(i):
 with zipfile.ZipFile(P/('trait'+str(i))) as z:
  strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
  rows=ET.fromstring(z.read('xl/worksheets/sheet1.xml')).find('{*}sheetData')
  out={}
  for r in list(rows)[1:]:
   cells={c.attrib['r'][0]:strings[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v') for c in r if c.findtext('{*}v') is not None}
   if cells.get('B','').strip():
    assert cells['A'] not in out
    out[cells['A']]=float(cells['B'])
  return out
def bounds(a,e,d):
 # All three arrays indexed by admissible starting stages. Values in probability units.
 v=e-d; cand=[(float(x),j,j,1.) for j,x in enumerate(v)]
 for i,j in itertools.combinations(range(len(a)),2):
  b=a[i]-a[j];c=d[i]-d[j];g=e[i]-e[j]
  if b==0 or c*g<=0:continue
  x=(np.sqrt(a[i]*a[j]*g/c)-a[j])/b
  if 0<x<1:
   y=(x*a[i]*e[i]+(1-x)*a[j]*e[j])/(x*a[i]+(1-x)*a[j])-x*d[i]-(1-x)*d[j]
   cand.append((float(y),i,j,float(x)))
 return min(cand),max(cand)
def load(k):
 if '--trusted-local-cache' in sys.argv:
  import pickle
  return pickle.load((P/(k+'.pkl')).open('rb'))
 import rdata
 with warnings.catch_warnings():
  warnings.simplefilter('ignore');return next(iter(rdata.read_rda(P/(k+'.RData')).values()))
def extract(k):
 D=load(k);m=D['metadata'];counts=dict(total=len(m))
 for col,v in [('Kingdom','Plantae' if k=='plant' else 'Animalia'),('ProjectionInterval',1),('MatrixCaptivity','W'),('MatrixTreatment','Unmanipulated'),('MatrixSeasonal','No'),('MatrixCriteriaAge','No'),('MatrixSplit','Divided')]:
  s=m[col];m=m[(pd.to_numeric(s,errors='coerce') if col=='ProjectionInterval' else s)==v];counts[col]=len(m)
 m=m[m.MatrixComposite.isin(['Individual','Mean'])];counts['types']=len(m)
 for idx,r in m.iterrows():
  i=D['metadata'].index.get_loc(idx);mc=D['matrixClass'][i];M=D['mat'][i]
  assert int(mc.MatrixID.iloc[0])==int(r.MatrixID)
  u=np.array(M['matU'],float);f=np.array(M['matF'],float)
  if not (np.isfinite(u).all() and np.isfinite(f).all() and u.min()>=0 and f.min()>=0 and u.sum(0).max()<=1.001+1e-12):continue
  counts['valid']=counts.get('valid',0)+1
  excess=max(0.,u.sum(0).max()-1);u/=np.maximum(u.sum(0),1)
  J=np.flatnonzero((mc.MatrixClassOrganized.to_numpy()=='active')&(f.sum(0)>0))
  if len(J)==0:continue
  name=str(r.Genus)+' '+str(r.Species)
  if pd.isna(r.Genus) or pd.isna(r.Species) or pd.isna(r.Family):continue
  ref=str(r.DOI_ISBN) if pd.notna(r.DOI_ISBN) else str(r.Authors)+' '+str(r.YearPublication)+' '+str(r.Journal)
  ref=ref.lower().strip().removeprefix('https://doi.org/').removeprefix('http://dx.doi.org/')
  meta=dict(db=k,id=int(r.MatrixID),kind=r.MatrixComposite,species=name,family=r.Family,form=r.OrganismType,study=ref,authors=r.Authors,year=r.YearPublication,journal=r.Journal,doi=r.DOI_ISBN,n=len(J),dim=len(u),excess=excess,stages=json.dumps([str(mc.MatrixClassAuthor.iloc[j]) for j in J],ensure_ascii=False))
  A=np.eye(len(u))[:,J];S=[A.sum(0)]
  for t in range(11):A=u@A;S.append(A.sum(0))
  S=np.array(S);d=1-S[1]
  for t in [1,5,10]:
   a=S[t]
   if a.min()<=0:continue
   e=1-S[t+1]/a;lo,hi=bounds(a,e,d)
   x=rng.dirichlet(np.ones(len(J)),100);test=(x@(a*e))/(x@a)-x@d
   assert test.min()>=lo[0]-1e-11 and test.max()<=hi[0]+1e-11
   def mix(c):
    y=np.zeros(len(J));y[c[1]]+=c[3];y[c[2]]+=1-c[3]
    assert abs(y@(a*e)/(y@a)-y@d-c[0])<1e-10
    return json.dumps(y.tolist())
   yield dict(**meta,t=t,minS=a.min(),q0=100*d.mean(),delta=100*(a@e/a.sum()-d.mean()),first=100*(e-d)[0],lo=100*lo[0],hi=100*hi[0],pureLo=100*min(e-d),pureHi=100*max(e-d),mixLo=mix(lo),mixHi=mix(hi),survival=json.dumps(S[:t+2].tolist()))
 print(k,counts,flush=True)
def main():
 h={}
 for fn,url in urls.items():
  if not (P/fn).exists():urllib.request.urlretrieve(url,P/fn)
  h[fn]=[url,hashlib.sha256((P/fn).read_bytes()).hexdigest()]
 (O/'sources.json').write_text(json.dumps(h,indent=2))
 for i in [205,206]:print(i,len(trait(i)),flush=True)
 z=pd.DataFrame(row for k in ['plant','animal'] for row in extract(k))
 z.to_csv(O/'matrices.csv',index=False)
if __name__=='__main__':main()

