"""Age contrasts from independent physiological and demographic studies."""
import sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import brentq
D=Path(sys.argv[1])
O=Path(__file__).resolve().parent
rng=np.random.default_rng(20261209)
rows=[]
def record(sp,stage,method,n,dead,time,h):
    rows.append(dict(species=sp,stage=stage,method=method,n=n,dead=dead,exposure=time,h=h))
def interval(sp,stage,method,n,dead,dt):
    record(sp,stage,method,n,dead,n*dt,-np.log1p(-dead/n)/dt)
def rate(sp,method,t,y,windows):
    for stage,l,u in windows:
        time=np.clip(t-l,0,u-l).sum()
        deaths=((t>=l)&(t<u)&(y==1)).sum()
        record(sp,stage,method,(t>=l).sum(),deaths,time,deaths/time)
def human(c):
    demo=pd.read_sas(D/('DEMO'+c+'.xpt'))[['SEQN','RIDAGEYR','RIAGENDR','SDMVSTRA','SDMVPSU','WTMEC2YR']]
    a=[]
    for line in (D/(c+'.dat')).read_text().splitlines():
        if line[14]!='1' or line[15] not in '01':continue
        months=line[39:].split()
        if len(months)==1:months=[months[0][:3],months[0][3:]]
        assert len(months)==2
        if months[1]!='.':a.append([int(line[:6]),int(line[15]),float(months[1])])
    g=demo.merge(pd.DataFrame(a,columns=['SEQN','death','months']),validate='1:1')
    g=g[g.RIDAGEYR.between(20,76)&(g.WTMEC2YR>0)&((g.death==1)|(g.months>=48))].copy()
    g['y']=((g.death==1)&(g.months<=48)).astype(int)
    g['stage']=np.select([g.RIDAGEYR<40,g.RIDAGEYR<=60],['young','mid'],default='old')
    g['cluster']=c+'_'+g.SDMVSTRA.astype(str)+'_'+g.SDMVPSU.astype(str)
    return g
human_data=pd.concat([human(c) for c in 'GH'])
for stage,g in human_data.groupby('stage'):
    interval('human',stage,'main',len(g),g.y.sum(),4)
    record('human',stage,'weighted',len(g),g.y.sum(),4*len(g),-np.log1p(-np.average(g.y,weights=g.WTMEC2YR))/4)
    for sex,f in g.groupby('RIAGENDR'):interval('human',stage,'sex'+str(int(sex)),len(f),f.y.sum(),4)
for stage,n,dead in [('young',163,6),('old',100,19)]:interval('dog',stage,'main',n,dead,1)
for stage,years in [('young',[(166,3),(163,6),(157,6)]),('old',[(112,12),(100,19),(81,22)])]:
    record('dog',stage,'three_years',years[0][0],sum(d for n,d in years),np.nan,np.mean([-np.log1p(-d/n) for n,d in years]))
z=zipfile.ZipFile(D/'raz20.zip')
def raz(name):return pd.read_csv(z.open('cleaned_datasets/'+name+'.csv'))
for sex in ['F','M']:
    g=raz('Mice_'+sex)
    for half in [1,2]:
        rate('mouse',('main' if sex=='F' and half==1 else sex+str(half)),g['death times']/365.25,g.events,
            [(s,(m-half)/12,(m+half)/12) for s,m in [('young',4),('old',20)]])
g=pd.concat([raz('Sweden_'+s+'_1910') for s in ['F','M']])
rate('human','Sweden_reconstructed',g['death times'],g.events,[('young',20,40),('mid',40,61),('old',61,77)])
g=pd.read_csv(D/'nmr4.csv')
rate('naked','main',g.days/365.25,g.death,[('young',2,6),('mid',8,14),('old',17,25)])
rate('naked','wider',g.days/365.25,g.death,[('young',2,10),('old',15,25)])
t=pd.read_csv(D/'pine20.csv')
for (k,old),g in t.groupby(['sample','old']):
    # Constant annual intensity matching total predicted deaths at observed intervals.
    h=brentq(lambda a:(-np.expm1(-a*g.dt)).mean()-g.y.mean(),0,5)
    record('pine','old' if old else 'young',k,len(g),g.y.sum(),g.dt.sum(),h)
b=t[t['sample']=='main_shared'].groupby(['plot','old']).agg(y=('y','mean'),dt=('dt','mean')).reset_index()
for old,g in b.groupby('old'):
    record('pine','old' if old else 'young','equal_plot',len(g),np.nan,np.nan,-np.log1p(-g.y.mean())/g.dt.mean())
m=pd.DataFrame(rows)
m.to_csv(O/'mortality.csv',index=False)
p=pd.read_csv(O/'physiology.csv')
p['R']=p.challenge/p.ordinary
def ratios(d,index,col):
    a=d.pivot(index=index,columns='stage',values=col)
    assert a.young.notna().all() and a.old.notna().all()
    return a.old/a.young
r=ratios(p,['species','variant'],'R').rename('Rratio').reset_index()
r['x']=-np.log(r.Rratio)
h=ratios(m,['species','method'],'h').rename('Hratio').reset_index()
assert (h.Hratio>0).all()
h['y']=np.log(h.Hratio)
r.to_csv(O/'reserve.csv',index=False)
h.to_csv(O/'contrasts.csv',index=False)
a=r[r.variant=='main'].merge(h[h.method=='main'],on='species',validate='1:1').set_index('species')
def estimate(f):
    return max(0.,np.dot(f.x,f.y)/np.dot(f.x,f.x))
def score(a,scenario):
    rows=[]
    for sp,v in a.iterrows():
        train=a.drop(sp)
        assert sp not in train.index
        for model,q in [('held_out',estimate(train)),('constant',0.),('unit',1.)]:
            yhat=q*v.x
            rows.append(dict(scenario=scenario,species=sp,model=model,q=q,Rratio=v.Rratio,actual=v.Hratio,
                             predicted=np.exp(yhat),log_error=yhat-v.y,factor=np.exp(abs(yhat-v.y))))
    return rows
res=score(a,'main')+score(a.drop('pine'),'mammals')
for sp,v in [('human','50W'),('dog','moderate'),('dog','mild'),('pine','constant_demand'),('pine','mean_flux'),('pine','bright_flux')]:
    b=a.copy()
    b.loc[sp,['Rratio','x']]=r[(r.species==sp)&(r.variant==v)][['Rratio','x']].iloc[0]
    res.extend(score(b,v))
for sp,k in [('human','weighted'),('human','Sweden_reconstructed'),('dog','three_years'),('naked','wider'),('mouse','F2'),('pine','equal_plot')]:
    b=a.copy()
    b.loc[sp,['Hratio','y']]=h[(h.species==sp)&(h.method==k)][['Hratio','y']].iloc[0]
    res.extend(score(b,k))
b=a.copy()
b['Rratio']=ratios(p[p.variant=='main'],'species','challenge')
b['x']=-np.log(b.Rratio)
res.extend(score(b,'fixed_demand_all'))
for sp,v in a.iterrows():
    train=a.drop('pine') if sp=='pine' else a.loc[['pine']]
    q=estimate(train)
    res.append(dict(scenario='kingdom',species=sp,model='held_out',q=q,Rratio=v.Rratio,actual=v.Hratio,
                    predicted=np.exp(q*v.x),log_error=q*v.x-v.y,factor=np.exp(abs(q*v.x-v.y))))
s=pd.DataFrame(res)
s.to_csv(O/'predictions.csv',index=False)
e=s.groupby(['scenario','model']).agg(MALE=('log_error',lambda v:abs(v).mean()),count=('species','size')).reset_index()
e['geometric_factor']=np.exp(e.MALE)
e.to_csv(O/'errors.csv',index=False)
print(s[(s.scenario=='main')&(s.model=='held_out')].round(4).to_string(index=False))
print(e[e.scenario.isin(['main','mammals','kingdom'])].round(3).to_string(index=False))

