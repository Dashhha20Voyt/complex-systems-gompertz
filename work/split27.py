from pathlib import Path
d=Path('outputs/joint-failure')
s=(d/'connectivity.py').read_text();p=s.index('X=np.vstack');(d/'leaf_data.py').write_text(s[:p]);(d/'connectivity.py').write_text('from leaf_data import *\n'+s[p:])

