from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy.stats import beta
O=Path(__file__).resolve().parent
us=pd.read_csv(O/'us_e.csv');rows=[]
for (size,year),g in us.groupby(['size','year']):
 assert np.array_equal(g.age,np.arange(14))
 for start in [3,5]:
  e=g.e.to_numpy()[start:start+9];x=np.arange(8)-3.5;w=x/(x@x)
  # Enclose every slope, allowing each reconstructed log risk its own worst rounding error.
  def risk(u,v):return np.log((e[1:]+.5+v)/(e[:-1]-.5+u))
  h=risk(0,0);l=risk(.005,-.005);r=risk(-.005,.005)
  assert (l>0).all()
  lo=np.where(w>0,np.log(l),np.log(r))@w;hi=np.where(w>0,np.log(r),np.log(l))@w
  b=np.log(h)@w
  assert lo<=b<=hi
  rows.append(dict(size=size,year=year,start=start,b=b,lo=lo,hi=hi,q8=1-np.exp(-h[8-start]),q3or5=1-np.exp(-h[0]),absolute=(h[-1]-h[0])/7))
s=pd.DataFrame(rows);s.to_csv(O/'slopes.csv',index=False)
print(s.groupby(['start','size']).mean().round(4))
for a in [3,5]:
 g=s[s.start==a].set_index(['size','year'])
 d=g.loc['Giant']-g.loc['Small']
 print(a,d.b.round(4).tolist(),(g.loc['Giant'].lo-g.loc['Small'].hi).round(4).tolist(),d.absolute.round(4).tolist())
# Check conditional log-convexity, accounting for the search over ages via simultaneous bounds.
z=pd.read_csv(O/'uk_counts.csv')
for name,g in z.groupby('table'):
 assert np.all(np.diff(g.age)==1)
 assert np.all(np.diff(g.alive)==-g.dead.to_numpy()[:-1]),name
z=z[z.age.between(2,14)].copy()
rows=[]
for name,g in z.groupby('table'):
 m=len(g) if name=='all' else len(z[z.table!='all'])
 d=g.dead.to_numpy();n=g.alive.to_numpy();q=d/n
 assert (q<1).all()
 alpha=.05/(2*m)
 l=beta.ppf(alpha,np.maximum(1,d),n-d+1);l[d==0]=0
 u=beta.ppf(1-alpha,d+1,n-d)
 def H(q):return -np.log1p(-q)
 for tag,bottom,top in [('point',q,q),('simultaneous',l,u)]:
  best=(0,-1,-1,-1)
  for i,j,k in itertools.combinations(range(len(g)),3):
   if bottom[j]==0 or top[i]*top[k]==0:continue
   w=(k-j)/(k-i)
   v=np.log(H(bottom[j]))-w*np.log(H(top[i]))-(1-w)*np.log(H(top[k]))
   best=max(best,(v,i,j,k))
  v,i,j,k=best
  rows.append(dict(table=name,mode=tag,m=m,D=v,factor=np.exp(v/2),ages='/'.join(str(g.age.iloc[a]) for a in [i,j,k]) if v else '',q_mid=bottom[j] if v else '',q_left=top[i] if v else '',q_right=top[k] if v else ''))
r=pd.DataFrame(rows);r.to_csv(O/'convex.csv',index=False)
print(r[(r.table=='all')|((r['mode']=='simultaneous')&(r.D>0))].to_string(index=False))

