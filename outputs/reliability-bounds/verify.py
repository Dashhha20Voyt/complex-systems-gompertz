from prepare import *
def read(n):return pd.read_csv(O/(n+'.csv'))
d=pd.read_csv(P/'fia13.csv',dtype={'window':str})
v=d[d.state.isin(test)]
assert len(v)==11771 and v.y.sum()==1422 and len(d)-len(v)==19448
assert v['plot'].nunique()==4732
assert not set(d[d.state.isin(train)]['plot'])&set(v['plot'])
assert v.groupby('window').dt.nunique().max()==1
j=v[v.sp==65].copy();j['band']=np.where(j.TOTAGE<=77,1,np.where(j.TOTAGE<=140,2,3))
j['ext']=j.cause.isin([30,80]);j['bio']=j.cause.isin([10,20])
j.groupby(['state','band']).agg(n=('y','size'),dead=('y','sum'),fire_land=('ext','sum'),biotic=('bio','sum')).to_csv(O/'juniper_states.csv')
for label,g in [('pooled',j),('CO',j[j.state=='CO']),('without_ID',j[j.state!='ID'])]:
 a=g.groupby('band')[['y','ext']].mean();diff=a.loc[1]-a.loc[3];print(label,a.y.tolist(),diff.ext/diff.y)
a=read('scores');a=a[(a.task=='main')&(a['mode']=='new_both')].set_index('model')
assert a.loc['stem','gain']<0<a.loc['stem','gain2']
b=read('bands');b=b[(b.task=='main')&(b['mode']=='new_both')]
s=read('species');s=s[(s.task=='main')&(s['mode']=='new_both')&(s.n>=100)]
out=[]
for _,r in s.iterrows():
 g=b[(b.species_name==r.species_name)&(b.model==r.model)].sort_values('band')
 assert len(g)==3 and np.isclose(np.average(g.pred,weights=g.n),r.pred)
 out.append(dict(species=r.species_name,model=r.model,level=.8<=r.ratio<=1.25,bands=g.ratio.between(.8,1.25).all(),direction=(g.obs.iloc[-1]-g.obs.iloc[0])*(g.pred.iloc[-1]-g.pred.iloc[0])>0))
c=pd.DataFrame(out);c.to_csv(O/'criteria.csv',index=False);print(c.groupby('model')[['level','bands','direction']].sum())
z=read('exact_checks');assert len(z)==6480 and (z.low<=z.h+2e-8).all() and (z.high>=z.h-2e-8).all()
assert (z.dlo<=z.dh+2e-8).all() and (z.dhi>=z.dh-2e-8).all()
assert (z[z.sign!=0].dh*z[z.sign!=0].sign>0).all()
b=read('gompertz');assert (b.low<=b.exact+1e-10).all() and (b.high>=b.exact-1e-10).all()
# Independent matrix exponential check with a time-homogeneous three-node threshold model.
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from itertools import product
X=np.array(list(product([0,1],repeat=3)));f=(X.sum(1)>=2).astype(float);A=np.zeros((8,8))
a=np.array([.15,.42,.71]);b=np.array([.52,.38,.26]);p=np.array([.1,.3,.2]);v=.6
for j,x in enumerate(X):
 for i in range(3):A[j,j^(4>>i)]=b[i] if x[i] else a[i]
 A[j,j]=-A[j].sum()-v*f[j]
def dist(p):return np.prod(np.where(X,p,1-p),axis=1)
def rhs(t,z):
 l,u=z.reshape(2,3);return np.r_[a*(1-l)-b*l-v*l*(1-l),a*(1-u)-b*u]
times=np.linspace(0,8,161);sol=solve_ivp(rhs,[0,8],np.r_[p,p],t_eval=times,rtol=1e-12,atol=1e-14)
rows=[]
for t,z in zip(times,sol.y.T):
 w=dist(p)@expm(t*A);h=v*w@f/w.sum();lo=v*dist(z[:3])@f;hi=v*dist(z[3:])@f
 assert lo-1e-12<=h<=hi+1e-12
 rows.append(dict(t=t,low=lo,high=hi,exact=h))
pd.DataFrame(rows).to_csv(O/'example.csv',index=False);print(rows[80]);print('Checks passed')

