"""Additional geographic check chosen after the primary screen. Run after check_state."""
from check_state import calc,raw,out
import pandas as pd
a=pd.read_csv(raw/'external.csv')
a=a[a.species=='Pinus contorta'].copy()
a['old']=a.age>62
a['dt']=a.dt.round(10)
keys=['z','dt','cluster']
rows=[]
for region,g in [('combined',a),*a.groupby('region')]:
 v=calc(g.dropna(subset=['y']),keys)
 v.update(region=region,total=len(g),known=int(g.y.count()))
 for name,fill in [('min_missing',~g.old),('max_missing',g.old)]:
  w=calc(g.assign(y=g.y.fillna(fill.astype(float))),keys)
  v[name]=w.get('gap');v['all_n']=w['n']
 rows.append(v)
r=pd.DataFrame(rows)
r.to_csv(out/'transfer.csv',index=False)
print(r.round(3).to_string(index=False))

