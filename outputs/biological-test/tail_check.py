from pathlib import Path
import numpy as np,pandas as pd
o=Path(__file__).resolve().parent
r=[]
for (size,y),g in pd.read_csv(o/'us_e.csv').groupby(['size','year']):
 e=g.e.to_numpy();h=np.log((e[1:]+.5)/(e[:-1]-.5))
 for a in [3,5]:
  r.append(dict(size=size,year=y,start=a,end=a+6,b=np.polyfit(np.arange(7),np.log(h[a:a+7]),1)[0]))
p=pd.DataFrame(r);p.to_csv(o/'shorter.csv',index=False)
a=p[p.start==3].pivot(index='year',columns='size',values='b')
b=p[p.start==5].pivot(index='year',columns='size',values='b')
print(a.mean(),b.mean(),sum(a.Giant>b.Giant),sum(a.Giant>a.Small),sum(b.Giant<b.Small))
