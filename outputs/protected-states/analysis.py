"""Aggregate analysis. No individual records in the output folder."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,zipfile,io,json,math,itertools
from scipy.stats import beta
from scipy.optimize import brentq
D=Path(__file__).resolve().parent
cache,worm,cr=map(Path,sys.argv[1:4])
files=[cache/'base.csv',cache/'plant.csv',worm,cr]
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
hashes={p.name:sha(p) for p in files}
(D/'hashes.json').write_text(json.dumps(hashes,indent=2))
assert hashes['base.csv']=='b9378855deb1bf791a7525a397d605994a68be08ee29542b1b8230c0960c18a2'
assert sha(worm)=='628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f'
assert sha(cr)=='cb1c4f28de8aaec8c8c4b1eca498eace1c2c8c847dd443bd5314d42a70d6e4ae'
def save(name,rows):
 a=pd.DataFrame(rows);a.to_csv(D/(name+'.csv'),index=False,float_format='%.12g');return a
nan=np.nan
def ratio(a,b):return float(a/b) if b else nan
def cp(k,n,alpha=.05):
 if not n:return (0.,1.)
 return (0. if k==0 else beta.ppf(alpha/2,k,n-k+1),1. if k==n else beta.ppf(1-alpha/2,k+1,n-k))
def summ(t,key):
 n=len(t);m=t.y.count();k=int(t.y.sum());j=t.cluster.nunique()
 return {key+p:v for p,v in dict(n=n,known=m,deaths=k,clusters=j,risk=ratio(k,m),min=ratio(k,n),max=ratio(k+n-m,n)).items()}
b=pd.read_csv(files[0],low_memory=False)
b=b[b['first']].copy()
rows=[]
for sp,g in b.groupby('species'):
 a=g[g.region=='original']
 for name,v in [('all',a),('A',a[a.train]),('B',a[~a.train]),('external',g[g.region!='original'])]:
  if not len(v):continue
  t=v[v.z==0];u=v[v.z!=0];r=dict(species=sp,part=name,dt_years=v.dt.median(),**summ(t,'j_'),**summ(u,'rest_'))
  # descriptive cluster sandwich for contrast of two complete-case risks
  x=v.dropna(subset=['y']).copy();m=x.z.eq(0)
  if m.any() and (~m).any():
   score=np.where(m,(x.y-r['j_risk'])/m.sum(),-(x.y-r['rest_risk'])/(~m).sum())
   z=pd.Series(score,index=x.index).groupby(x.cluster).sum();r['observed_clusters']=len(z)
   if len(z)>=30:r['gap_se']=np.sqrt((z*z).sum()*len(z)/(len(z)-1))
  rows.append(r)
screen=save('screen',rows)
assert len(screen.query("part=='all'"))==25
# Check the hydraulic sign using the definition TLP minus P50 in the original dataset.
with zipfile.ZipFile(cr) as z:
 def read(f):return pd.read_csv(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('/'+f+'.csv') and not n.startswith('__')))),encoding='latin1')
 tr=read('traits_database').dropna(subset=['HSM_MPa']);a=read('ENSO_mortbyIND')
assert np.allclose(tr.HSM_MPa,tr.TLP_MPa-tr.P50_MPa)
s=tr[['species','HSM_MPa','genus','specific_epithet']].merge(a.groupby('species').mort.agg(['size','sum']),on='species',validate='one_to_one')
save('hydraulic',s)
print('hydraulic',s.groupby(s.HSM_MPa>0)[['size','sum']].agg(['size','sum']))
# Interval data: j at baseline, y death over interval, loss functional exit, cluster.
plants=pd.read_csv(files[1]);assert not plants.duplicated(['Individual','Month']).any()
plants=plants[plants.Individual.ne(90)].copy()
assert not (plants.pivot(index='Individual',columns='Month',values='Mortality').eq('dead').astype(int).diff(axis=1)<0).any().any()
x=pd.read_csv(worm).query('control==1').copy()
assert len(x)==8535 and x.Censored.eq(0).all() and x.status.eq(1).all()
assert x.e_wrm.is_unique
x['cluster']=x.Experiment+'/'+x['Plate.Name']
v=x[x.Experiment.eq('four_temp_scaling')].copy()
key=lambda k:hashlib.sha256(('protected1/'+k).encode()).hexdigest()
assign={k:'ABC'[i%3] for i,k in enumerate(sorted(v.cluster.unique(),key=key))}
v['part']=v.cluster.map(assign)
o=x[x.Experiment.ne('four_temp_scaling')&x.food.eq('UV')&x.temperature.eq(20)].copy()
o['part']='A'
save('worm_order',[dict(sample=k,n=len(a),plates=a.cluster.nunique(),reversed=(a.slow_age>a.expansion).sum(),tied=(a.slow_age==a.expansion).sum(),before=(a.slow_age<a.expansion).sum()) for k,a in [('all_controls',x),('main',v),('other_UV',o)]])
samples={}
for threshold in [.70,.75,.80]:
 for age,offset in [('young',12),('old',72)]:
  cells=[]
  for t,u in zip([1,3,7,9,10],[3,7,9,10,12]):
   f=plants[(plants.Age==age)&(plants.Month==t)&(plants.Mortality=='alive')].copy()
   f['y']=f.Individual.map(plants[plants.Month==u].set_index('Individual').Mortality).map({'dead':1.,'alive':0.})
   f['missing_marker']=f['Fv/Fm'].isna()|f['# Rosettes'].isna()
   f['j']=(f['Fv/Fm']>=threshold)&(f['# Rosettes']>=2)
   f['part']=f.Block.str[0].map({'1':'A','2':'B','3':'C'});f['cluster']=f.Block.str[0]
   f['loss']=np.nan
   cells.append((t+offset,u+offset,f))
  samples['plant_'+age+'_'+str(threshold)]=cells
for tag,src in [('worm',v),('worm_transfer',pd.concat([o,v[v.part!='A']]))]:
 cells=[]
 for t in range(12,22,2):
  u=t+2;f=src[src.expansion>t].copy();f['j']=f.slow_age>t
  f['missing_marker']=False;f['y']=(f.expansion<=u).astype(int);f['loss']=(f.slow_age<=u).astype(int)
  cells.append((t,u,f))
 samples[tag]=cells
# Added sensitivity after the primary analysis. Age-band approximation, NOT a cohort life table.
for sp in ['Pseudotsuga menziesii','Pinus ponderosa']:
 h=b[(b.region=='original')&(b.species==sp)&b.dt.between(9.5,10.5)].copy()
 m={k:'ABC'[i%3] for i,k in enumerate(sorted(h.cluster.unique(),key=key))}
 h['part']=h.cluster.map(m);h['j']=h.z.eq(0);h['loss']=np.nan;h['missing_marker']=False
 samples[sp.split()[0]]=[(t+10,t+20,h[h.age.ge(t)&h.age.lt(t+20)]) for t in range(20,120,20)]
# CP intervals are an optimistic iid sensitivity. Also show a bounded-cluster check.
# Per five-interval comparison allow 30 proportions, two sides, Bonferroni.
alpha=.05/30
def ci(g,col,mode):
 if not len(g):return (0.,1.)
 k=int(g[col].sum());n=len(g);p=k/n
 if mode=='point':return (p,p)
 if mode=='iid':return cp(k,n,alpha)
 w=g.groupby('cluster').size().values/n
 h=math.sqrt(.5*np.dot(w,w)*math.log(2/alpha))
 return (max(0.,p-h),min(1.,p+h))
def H(p):return -math.log1p(-p) if p<1 else math.inf
def lr(a,b): # log ratio, widened at 0/0
 return math.log(a/b) if a>0 and b>0 else (math.inf if a>0 else -math.inf)
details=[];bands=[];audit=[]
for name,cells in samples.items():
 for t,u,g in cells:
  for part in ['A','B','C','pool']:
   f=g if part=='pool' else g[g.part==part];j=f[f.j]
   details.append(dict(sample=name,t=t,u=u,part=part,marker_missing=f.missing_marker.sum(),**summ(j,'j_'),**summ(f[~f.j],'rest_')))
  A,B,C=[g[(g.part==k)&g.y.notna()] for k in 'ABC']
  J=A[A.j];S=B[B.y==0];assert set(A.cluster).isdisjoint(B.cluster) and set(C.cluster).isdisjoint(set(A.cluster)|set(B.cluster))
  p=B.j.mean();q=S.j.mean();cal=J.y.mean();obs=C.y.mean()
  ratioJ=ratio(q,p);estimate=1-(1-cal)/ratioJ if ratioJ>0 and np.isfinite(cal) else nan
  audit.append(dict(sample=name,t=t,u=u,nA=len(A),nJ=len(J),nB=len(B),nC=len(C),deathA_J=cal,lossA_J=J.loss.mean(),start_share=p,surv_share=q,R=ratioJ,estimate_raw=estimate,check_C=obs,check_J=C[C.j].y.mean(),C_j_n=C.j.sum(),C_j_deaths=C[C.j].y.sum()))
  for mode in ['point','iid','cluster']:
   a,b1=ci(B,'j',mode);c,d=ci(S,'j',mode);lc,hc=ci(C,'y',mode)
   # R for the focal and complementary category. Missing support => no such restriction.
   l1=lr(c,b1) if b1>0 else -math.inf
   h1=lr(d,a) if a>0 else math.inf
   l2=lr(1-d,1-a) if a<1 else -math.inf
   if mode=='point' and (not len(S) or not len(B)):l1=l2=-math.inf;h1=math.inf
   for kind in (['free','cal','exit'] if name.startswith('worm') else ['free','cal']):
    low,high=0.,1.
    if kind=='cal':low,high=ci(J,'y',mode)
    if kind=='exit':high=ci(J,'loss',mode)[1]
    lo=max(0.,l1,l2)
    if np.isfinite(l1):lo=max(lo,l1+H(low))
    hi=h1+H(high) if high<1 and np.isfinite(h1) else math.inf
    if mode=='point' and q==0 and p>0 and kind!='free' and high<1:hi=-math.inf
    invalid=lo>hi+1e-10
    bands.append(dict(sample=name,t=t,u=u,mode=mode,kind=kind,L=lo,U=hi,incompatible=invalid,check_lo=H(lc),check_hi=H(hc),covers_point=(not invalid and lo-1e-10<=H(obs)<=hi+1e-10),overlap_check=(not invalid and lo<=H(hc)+1e-10 and hi>=H(lc)-1e-10)))
save('counts',details);save('transfer',audit);save('bands',bands)

# Exact compatibility on the five intervals, up to numerical root precision.
def logint(a,b,h,fam):
 if fam=='G':
  if h==0:return math.log(b-a)
  return h*b+math.log(-math.expm1(-h*(b-a)))-math.log(h)
 if h==0:return math.log(math.log(b/a)) # limiting p=0, only for bracketing
 return h*math.log(b)+math.log(-math.expm1(h*math.log(a/b)))-math.log(h)
def feasible(times,L,U,fam,tol):
 if np.any(L>U+1.e-10) or min(U)<=0:return False
 low=np.array([math.log(x) if x>0 else -math.inf for x in L])-tol
 high=np.log(U)+tol
 if fam=='flat':
  z=np.log(times[:,1]-times[:,0]);return max(low-z)<=min(high-z)+1.e-11
 left=0.;right=math.inf
 for j,i in itertools.combinations(range(len(times)),2):
  def dif(h):return logint(*times[i],h,fam)-logint(*times[j],h,fam)
  def root(v):
   top=1.
   while dif(top)<v:top*=2
   return brentq(lambda h:dif(h)-v,0.,top,xtol=1e-13)
  l=low[i]-high[j];u=high[i]-low[j]
  if u<=dif(0.):return False
  if l>dif(0.):left=max(left,root(l))
  if np.isfinite(u):right=min(right,root(u))
 return bool(left<=right+1.e-10 and right>0)
def classify(key,times,L,U):
 rows=[]
 for f in [1.05,1.10,1.25]:
  row=dict(key,f=f)
  for fam in ['G','W','flat']:row[fam]=feasible(times,L,U,fam,math.log(f))
  # A single curve not close to *any* candidate is a decisive counterexample.
  # Clip unbounded upper ends to produce finite witnesses.
  ok=not np.any(L>U+1.e-10);witness=None
  if ok:
   cap=max(2.,float(max(L))*20);up=np.where(np.isinf(U),cap,U)
   if not any(row[v] for v in ['G','W','flat']):witness=L
   else:
    for vertex in itertools.product(*zip(L,up)):
     w=np.array(vertex)
     if not any(feasible(times,w,w,k,math.log(f)) for k in ['G','W','flat']):
      witness=w;break
  row['inconsistent']=not ok;row['outside_witness']='' if witness is None else '|'.join('%.12g'%v for v in witness)
  rows.append(row)
 return rows
classes=[]
for (name,mode,kind),g in pd.DataFrame(bands).groupby(['sample','mode','kind']):
 times=g[['t','u']].to_numpy()
 classes+=classify(dict(sample=name,mode=mode,kind=kind),times,g.L.to_numpy(),g.U.to_numpy())
 if kind=='free':classes+=classify(dict(sample=name,mode=mode,kind='check_only'),times,g.check_lo.to_numpy(),g.check_hi.to_numpy())
save('classes',classes)
print('done')

# Additional checks after reading primary results. Preserve plate membership across ages.
def contrast(tag,a):
 rng=np.random.default_rng(20261210)
 ages=np.arange(12,23,2)
 def counts(g,role):
  cols=[]
  for t in ages:
   j=g.slow_age.gt(t)
   if role=='A':cols.append(j.astype(float));continue
   alive=g.expansion.gt(t)
   assert not (j&~alive).any()
   cols.extend([alive.astype(float),(j&alive).astype(float)])
  m=pd.concat(cols,axis=1,ignore_index=True).groupby(g.cluster).sum().to_numpy()
  w=rng.multinomial(len(m),np.ones(len(m))/len(m),size=4000)
  return np.vstack([m.sum(0),w@m])
 A=counts(a,'A');B=counts(v[v.part=='B'],'B');C=counts(v[v.part=='C'],'C')
 def rat(X):return X[:,1:]/X[:,:-1]
 with np.errstate(divide='ignore',invalid='ignore'):
  share=B[:,1::2]/B[:,::2];pred=1-rat(A)/rat(share)
  actual=1-rat(C[:,::2])
  # risk in the initially active via endpoint activity among initially active survivors
  q=[];ref=[]
  for t in ages[:-1]:
   g=v[v.part.eq('B')];J=g[g.slow_age>t];retained=J.slow_age.gt(t+2).sum()/J.expansion.gt(t+2).sum()
   q.append(1-(a.slow_age.gt(t+2).sum()/a.slow_age.gt(t).sum())/retained)
   g=v[v.part.eq('C')];J=g[g.slow_age>t];ref.append(J.expansion.le(t+2).mean())
 result=[]
 for i,t in enumerate(ages[:-1]):
  r=dict(donor=tag,t=t,pred_J=q[i],check_J=ref[i],n_A_active=int(A[0,i]),n_B_active_end=int(B[0,2*i+3]))
  for k,y in [('pred',pred),('check',actual),('difference',pred-actual)]:
   z=y[1:,i];z=z[np.isfinite(z)]
   r.update({k:y[0,i],k+'_lo':np.quantile(z,.025),k+'_hi':np.quantile(z,.975),k+'_valid':len(z)})
  result.append(r)
 return result
save('movement_only',contrast('same',v[v.part=='A'])+contrast('other',o))
# Explicit observational alternatives under the main plug-in exit envelope only.
q=pd.DataFrame(bands);q=q[(q['sample']=='worm')&(q['mode']=='point')&(q.kind=='exit')].copy()
z=pd.DataFrame(audit);z=z[z['sample']=='worm'].sort_values('t')
examples=[]
for model,vals in [('constant',np.full(5,.42)),('Gompertz',.10*np.exp(.20*(q.t.to_numpy()-12))),('Weibull',.12*((q.u.to_numpy()**4-q.t.to_numpy()**4)/(14**4-12**4)))]:
 assert (q.L<=vals).all() and (vals<=q.U).all()
 for (_,r),h in zip(z.iterrows(),vals):
  pi=r.start_share;pj=r.surv_share
  riskJ=1-math.exp(-h)*pj/pi;riskRest=1-math.exp(-h)*(1-pj)/(1-pi)
  assert -1e-10<=riskJ<=r.lossA_J+1e-10 and 0<=riskRest<=1
  assert abs(pi*(1-riskJ)+(1-pi)*(1-riskRest)-math.exp(-h))<1e-10
  examples.append(dict(model=model,t=r.t,H=h,risk=1-math.exp(-h),required_J=riskJ,required_rest=riskRest,lossA=r.lossA_J))
save('alternatives',examples)
# Supplemental: cluster bootstrap in C for the end-to-start change over two days.
def check_change():
 g=v[v.part.eq('C')];t=[12,14,20,22]
 x=pd.concat([g.expansion.gt(s).astype(float) for s in t],axis=1,ignore_index=True).groupby(g.cluster).sum().to_numpy()
 rng=np.random.default_rng(927);w=rng.multinomial(len(x),np.ones(len(x))/len(x),size=10000)
 a,b,c,d=(w@x).T;z=b/a-d/c
 return [len(x),*np.quantile(z,[.025,.975])]
print('C plates and risk difference interval',check_change())
save('check_change',[dict(zip(['plates','lo','hi'],check_change()))])

# Post hoc comparisons. End-to-end change, unadjusted for covariates.
perf=[];summary=[];rng=np.random.default_rng(4137)
for name in ['worm','Pseudotsuga','Pinus','plant_young_0.75','plant_old_0.75']:
 cells=samples[name];vec=[];totals=[];cc=[]
 for t,u,g in cells:
  a=g[g.part=='A'];h=g[g.part=='C']
  r=next(k for k in audit if k['sample']==name and k['t']==t)
  vec.append((a.y.mean(),r['estimate_raw'],h.y.mean(),1-1/r['R'] if r['R'] else nan))
  totals.append([h.y.sum()/len(h),(h.y.sum()+h.y.isna().sum())/len(h)])
  cc.append(h.groupby('cluster').y.agg(['count','sum']))
 a,p,y,p0=np.asarray(vec).T
 summary.append(dict(sample=name,mae_cal=np.mean(abs(p-y)),mae_direct=np.mean(abs(a-y)),mae_zero=np.mean(abs(p0-y)),invalid_cal=sum(~((p>=0)&(p<=1))),invalid_zero=sum(~((p0>=0)&(p0<=1))),first_min=totals[0][0],first_max=totals[0][1],last_min=totals[-1][0],last_max=totals[-1][1]))
 if name.startswith('plant'):continue
 # Common cluster resampling across intervals. Simultaneous max absolute error in probability units.
 m=pd.concat(cc,axis=1).fillna(0).to_numpy();assert np.allclose(m.sum(0)[1::2]/m.sum(0)[::2],y)
 if name=='worm':w=rng.multinomial(len(m),np.ones(len(m))/len(m),size=10000);z=w@m
 else:
  z=np.vstack([rng.multinomial(len(m),np.ones(len(m))/len(m),size=100)@m for _ in range(50)])
 z=z[:,1::2]/z[:,::2];delta=np.quantile(abs(z-y).max(1),.95)
 diff=np.quantile(z[:,-1]-z[:,0],[.025,.975])
 lo=np.maximum(0,y-delta);hi=np.minimum(1,y+delta)
 times=np.array([(t,u) for t,u,_ in cells])
 perf.append(dict(sample=name,clusters=len(m),diff=y[-1]-y[0],lo=diff[0],hi=diff[1],radius=delta,**{f:feasible(times,-np.log1p(-lo),-np.log1p(-hi),f,math.log(1.05)) for f in ['G','W','flat']}))
print(save('endpoint_check',perf).to_string(index=False))
print(save('benchmarks',summary).to_string(index=False))
# Check that the retained marker share matches monotone status transitions for each constructed alternative.
for (t,u,g),(_,r) in zip(samples['worm'],pd.DataFrame(audit).query("sample=='worm'").iterrows()):
 f=g[g.part.eq('B')];p=f.loc[f.y.eq(0),'slow_age'].gt(u).mean()
 assert p<=r.surv_share+1e-12
z=pd.DataFrame(audit).query("sample=='worm'")
print('threshold',1-z.R.iloc[0]/z.R.iloc[-1])
print('all diagnostics completed')

# Post hoc physiological bound using cessation of any movement.
# Do not assume it always precedes the published mortality marker.
def marker_test():
 a=v[v.part.eq('A')];m=v[v.part.eq('B')];rr=[]
 for t,u,f in samples['worm']:
  j=a[a.slow_age>t];n=len(j)
  stop=int((j.movement_cessation<=u).sum())
  bypass=int(((j.expansion<=u)&(j.movement_cessation>u)).sum())
  h=m[m.expansion>t];sur=m[m.expansion>u]
  R=(sur.slow_age>t).mean()/(h.slow_age>t).mean()
  assert stop+bypass>=sum(j.expansion<=u)
  rr.append(dict(t=t,u=u,active=n,stop=stop,exceptions=bypass,cap=(stop+bypass)/n,R=R,L=math.log(R),U=math.log(R)+H((stop+bypass)/n)))
 s=save('second_marker',rr);print(s.to_string(index=False))
 print(save('second_classes',classify(dict(sample='worm_stop_plus_observed_exceptions'),s[['t','u']].to_numpy(),s.L.to_numpy(),s.U.to_numpy())).to_string(index=False))
 rng=np.random.default_rng(411)
 def weights(h,items):
  g=pd.concat(items,axis=1,ignore_index=True).groupby(h.cluster).sum().to_numpy(dtype=float)
  w=rng.multinomial(len(g),np.ones(len(g))/len(g),size=20000)
  return (w@g).T
 j=a.slow_age>12;k=a.movement_cessation<=14
 n,stop,extra=weights(a,[j,j&k,j&~k&(a.expansion<=14)])
 cols=[]
 for t in (12,20):
  live=m.expansion>t;sur=m.expansion>t+2;J=m.slow_age>t
  cols.extend([live,live&J,sur,sur&J])
 with np.errstate(divide='ignore',invalid='ignore'):
  g=weights(m,cols).reshape(2,4,-1)
  r=g[:,3]*g[:,0]/(g[:,2]*g[:,1]);crit=1-r[0]/r[1]
  margin=crit-stop/n;diff=(1-(stop+extra)/n)/r[0]-1/r[1]
  res=[]
  for key,val,point in [('critical',crit,1-s.R.iloc[0]/s.R.iloc[-1]),('extra_budget',margin,1-s.R.iloc[0]/s.R.iloc[-1]-s.stop.iloc[0]/s.active.iloc[0]),('lower_difference',diff,(1-s.cap.iloc[0])/s.R.iloc[0]-1/s.R.iloc[-1])]:
   y=val[np.isfinite(val)];l,h=np.quantile(y,[.025,.975]);res.append(dict(measure=key,point=point,lo=l,hi=h,valid=len(y)))
  print(save('marker_sensitivity',res).to_string(index=False))
 save('stop_order',[dict(sample=k,n=len(h),reverse=(h.movement_cessation>h.expansion).sum(),tie=(h.movement_cessation==h.expansion).sum()) for k,h in [('all',x),('main',v),('A',a)]])
marker_test()

