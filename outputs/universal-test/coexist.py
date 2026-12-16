from test import *
d=load();d=d[(d.domain=='tree')&d.sp.isin([65,106,133])].copy()
d['biotic']=d.y*d.agent.isin([10,20])
d['fire']=d.y*d.agent.eq(30);d['work']=d.y*d.agent.eq(80)
rows=[]
for sp in [106,133]:
 for lower in [80,100,120]:
  g=d[d.sp.isin([65,sp])&(d.age>=lower)].copy()
  for decade in [False,True]:
   g['bin']=(g.age//20 if decade else 0)
   v=g.groupby(['cluster','window','bin','sp'])[['biotic','fire','work','y','age']].mean().unstack().dropna()
   for col in ['biotic','fire','work','y','age']:
    w=v[col];a=w[65];b=w[sp];diff=b-a
    z=diff.groupby(level=0).agg(['sum','size']).to_numpy();rng=np.random.default_rng(128)
    s=z[rng.integers(len(z),size=(4000,len(z)))].sum(1)
    lo,hi=np.quantile(s[:,0]/s[:,1],[.025,.975])
    rows.append(dict(sp=sp,lower=lower,match20=decade,measure=col,plots=len(z),pairs=len(w),juniper=a.mean(),pine=b.mean(),diff=diff.mean(),lo=lo,hi=hi))
r=pd.DataFrame(rows);r.to_csv(O/'coexist.csv',index=False)
print(r[(r.lower==100)&r.measure.isin(['biotic','age','y'])].round(5).to_string(index=False))

