"""Only read the versioned public RData files. No cached pickle needed."""
import warnings,json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
raw=Path(sys.argv[1])
sys.path.extend(str(f) for f in raw.glob('*.whl'))
import rdata
src=json.loads((D/'sources.json').read_text())
selected=pd.read_csv(D/'selection.csv')
out=[]
for k in ['animal','plant']:
 f=raw/(k+'.RData')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==src[f.name][1]
 with warnings.catch_warnings():
  warnings.simplefilter('ignore');d=next(iter(rdata.read_rda(f).values()))
 print(k,d['mat'][0].keys(),flush=True)
 ids=set(selected.loc[selected.db==k,'id']);before=len(out)
 for i,ident in enumerate(d['metadata'].MatrixID):
  if int(ident) not in ids:continue
  meta=d['matrixClass'][i];assert int(meta.MatrixID.iloc[0])==int(ident)
  active=meta.MatrixClassOrganized.fillna('').eq('active').tolist()
  out.append(dict(db=k,id=int(ident),active=active,**{v:np.asarray(d['mat'][i]['mat'+v],float).tolist() for v in ['U','F','C','A']}))
 assert len(out)-before==len(ids)
 print(len(ids),flush=True)
 (raw/('twoways_'+k+'.json')).write_text(json.dumps(out[before:]),encoding='utf8')

