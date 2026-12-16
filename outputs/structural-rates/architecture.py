"""Exploratory dependence of rosette turnover on leaves per rosette. No mortality target in optimizer."""
from models import kernel,discrete,forecast
import pandas as pd,numpy as np,zipfile,sys
from scipy.optimize import minimize
from pathlib import Path
C=Path(sys.argv[1]);D=Path(__file__).resolve().parent
z=zipfile.ZipFile(C/'0v9n6j4.zip')
a=pd.read_csv(z.open('Size and Physiology Data.csv'),sep='\t',encoding='latin1',na_values=['.','. ']).sort_values(['Individual','Month'])
a['block']=a.Block.str[0];a['x']=a['# Rosettes'];a['end']=a.groupby('Individual').x.shift(-1)
L=a['Total Leaf #'];a['k']=L.where(L.mod(1)==0)/a.x
g=a[a.x.gt(0)&a.end.gt(0)&a.k.gt(0)].copy()
h=a[a.Month==0].copy()
assert h.k.gt(0).all()
def rates(z,k,model):
    b,d=np.exp(z[:2])
    s,t={'constant':(0,0),'sites':(1,0),'power':tuple(z[2:])}[model]
    return b*(k/10)**s,d*(k/10)**t
def estimate(v,model):
    x,y,k=[v[c].to_numpy() for c in ['x','end','k']]
    lp=kernel(x,y);t=np.ones(len(x))/12
    def objective(z):
        b,d=rates(z,k,model)
        with np.errstate(all='ignore'):
            p,q=discrete(t,b,d)
            value=-np.mean(lp(t,b,d)-np.log(-np.expm1(x*np.log(p))))
        return value if np.isfinite(value) else 1e5
    extra=[(-1.5,1.5)]*2 if model=='power' else []
    fs=[minimize(objective,[u,u]+[0]*len(extra),bounds=[(-6,4)]*2+extra,method='L-BFGS-B',options={'ftol':1e-12}) for u in (0.,1.,2.)]
    f=min(fs,key=lambda f:f.fun)
    assert f.success and sum(abs(u.fun-f.fun)<1e-6 for u in fs)>=2
    return f.x
pars=[];pred=[]
for model in ['constant','sites','power']:
 for block in sorted(h.block.unique()):
    v=g[g.block!=block];w=h[h.block==block];z=estimate(v,model)
    test=g[g.block==block];b,d=rates(z,test.k.to_numpy(),model);t=np.ones(len(test))/12
    p,_=discrete(t,b,d)
    ll=kernel(test.x.to_numpy(),test.end.to_numpy())(t,b,d)-np.log(-np.expm1(test.x.to_numpy()*np.log(p)))
    s,j={'constant':(0,0),'sites':(1,0),'power':tuple(z[2:])}[model]
    pars.append(dict(model=model,block=block,n=len(v),b10=np.exp(z[0]),d10=np.exp(z[1]),s=s,j=j,test=len(test),loglik=ll.sum()))
    b,d=rates(z,w.k.to_numpy(),model)
    p,_=forecast('BD',w.x.to_numpy(),1,b,d)
    pred.append(w[['Individual','Age','k']].assign(model=model,p=p))
v=pd.concat(pred)
v['death']=v.Individual.map(a[a.Month==12].set_index('Individual').Mortality.eq('dead').astype(int))
v['sq']=(v.p-v.death)**2
r=v.groupby(['model','Age']).agg(n=('p','size'),k=('k','mean'),pred=('p','mean'),observed=('death','mean'),brier=('sq','mean'))
r.to_csv(D/'architecture.csv');pd.DataFrame(pars).to_csv(D/'architecture_rates.csv',index=False)
print(r);print(pd.DataFrame(pars).round(3))

