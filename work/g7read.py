import rdata as r,pickle,warnings,sys
from pathlib import Path
warnings.simplefilter('ignore')
p=Path(__file__).parent/'g7src'
for name in ['plant','animal']:
 d=r.read_rda(p/(name+'.RData'))
 print(d.keys(),flush=True)
 x=next(iter(d.values()))
 print(type(x),x.keys() if isinstance(x,dict) else vars(x).keys(),flush=True)
 pickle.dump(x,(p/(name+'.pkl')).open('wb'))

