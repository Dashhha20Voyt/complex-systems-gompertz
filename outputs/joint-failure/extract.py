"""Convert Lu et al. processed RData into compact node and edge tables. Optional."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib
D=Path(__file__).resolve().parent;C=Path(sys.argv[1])
if len(sys.argv)>2:sys.path.extend(str(f) for f in Path(sys.argv[2]).glob('*.whl'))
import rdata
nodes=[];edges=[]
src=pd.read_csv(C/'graph_sources.tsv',sep='\t',names=['species','member','file','sha256']).drop_duplicates()
for row in src.itertuples():
    f=C/row.file;assert hashlib.sha256(f.read_bytes()).hexdigest()==row.sha256
    d=rdata.read_rda(f);v=d['X'];e=d['E_new']
    assert np.array_equal(v.new_region,np.arange(1,len(v)+1))
    assert np.array_equal(e,e.T) and not np.diag(e).any() and np.isin(e,[0,1]).all()
    i,j=np.where(np.triu(e,1))
    nodes.append(v.assign(leaf=f.stem,lower=float(d['T1'][0]),upper=float(d['T2'][0])))
    edges.append(pd.DataFrame(dict(leaf=f.stem,i=i,j=j)))
src.to_csv(D/'graph_sources.csv',index=False)
for n,x in [('nodes',nodes),('edges',edges)]:pd.concat(x).to_csv(D/(n+'.csv.gz'),index=False)
print(len(nodes),sum(map(len,nodes)),sum(map(len,edges)))

