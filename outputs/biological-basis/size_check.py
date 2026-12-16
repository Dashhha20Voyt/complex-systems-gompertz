"""Exploratory follow-up selected AFTER screening. Same tree preparation, plus diameter and baseline year."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,json
from scipy.stats import t
d=Path(__file__).resolve().parent
raw=Path(sys.argv[1])
src=(d/'upstream/source23.py').read_text(encoding='utf8')
assert src.count('CULL BHAGE')==1
ns={'__file__':str(d/'upstream/source23.py'),'__name__':'source23'}
exec(compile(src.replace('CULL BHAGE','CULL BHAGE DIA'),'<source23 plus diameter>', 'exec'),ns)
for f,(_,sha) in json.loads((d/'upstream/sources.json').read_text()).items():
 if f.startswith(('OR_','WA_','species13')):
  with (raw/f).open('rb') as fp: assert hashlib.file_digest(fp,'sha256').hexdigest()==sha,f
a=[ns['forest'](raw,state) for state in ['OR','WA']]
out=[]
def contrast(b,keys,label):
 s=b.groupby(keys,sort=False).old
 m=s.transform('mean')
 x=b.old-m
 use=x.ne(0);w=x@x
 if not w:return
 y=b.y;gap=x@y/w;res=y-b.groupby(keys,sort=False).y.transform('mean')-gap*x
 v=(x*res/w)[use].groupby(b.cluster[use]).sum()
 G=len(v);se=np.sqrt(G/(G-1)*(v@v));r=t.ppf(.975,G-1)*se
 out.append(dict(species=sp,endpoint=end,match=label,n=int(use.sum()),plots=G,gap=100*gap,lo=100*(gap-r),hi=100*(gap+r)))
for j,(sp,cut,end) in enumerate([('Pinus contorta',62,'death'),('Pseudotsuga menziesii',60,'signs')]):
 b=pd.concat([pair[j] for pair in a],ignore_index=True)
 b=b[b.species.eq(sp)].copy()
 if j:b['y']=b.end.astype(int).map(lambda n:n.bit_count()/3)
 b=b.dropna(subset=['y']).copy();b['old']=(b.age>cut).astype(int);b['dt']=b.dt.round(10)
 base=['cluster','dt','z'];contrast(b,base,'original')
 b=b[b.DIA.gt(0)].copy()
 k=base+['MEASYEAR'];contrast(b,k,'year')
 for width in [10,5,20]:
  b['size']=np.floor(b.DIA*2.54/width)
  fine=k+['size']
  p=b.groupby(fine).old.transform('mean');v=b[p.between(0,1,inclusive='neither')].copy()
  contrast(v,k,'same sample before '+str(width)+' cm')
  contrast(v,fine,'year and '+str(width)+' cm')
r=pd.DataFrame(out)
ref=pd.read_csv(d/'contrasts.csv')
for _,x in r[r.match=='original'].iterrows():
 v=ref[(ref.species==x.species)&(ref.outcome==x.endpoint)&(ref['mode']=='within')].iloc[0]
 assert abs(v.gap-x.gap)<1.e-6 and v.n==x.n
r.to_csv(d/'size.csv',index=False)
print(r.round(3).to_string(index=False))

