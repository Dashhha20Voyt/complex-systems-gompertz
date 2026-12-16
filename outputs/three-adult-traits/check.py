"""Reproduce the two-species exploratory audit, from this workspace. See protocol.txt."""
from pathlib import Path
import hashlib, zipfile, re, math, sys
import pandas as pd
import numpy as np
from scipy.stats import norm

O=Path(__file__).resolve().parent
I=O.parent/'organism-history'/'inputs'
Z=O.parents[1]/'work/data26/0v9n6j4.zip'
F=['G','R','P']
def key(i):return hashlib.sha256(('adult-v1:'+str(i)).encode()).hexdigest()
def split(df,group):
    a=df.copy()
    a['h']=a.id.map(key)
    a=a.sort_values('h')
    a['sample']=np.where(a.groupby(group).cumcount()%2==int('--swap' in sys.argv),'trait','test')
    assert a.id.is_unique
    return a.set_index('id')
def avg(xs):return float(np.mean(xs)) if len(xs) else np.nan
def triple(z):
    return [int(c>=a) for a,b,c in zip(z,z[1:],z[2:]) if np.isfinite([a,b,c]).all() and b<a]
def daph():
    d=pd.read_csv(I/'DaphniaIndividualData.csv',sep=';',decimal=',')
    e=pd.read_csv(I/'DaphniaEndpoints.csv',sep=';',decimal=',').rename(columns={'uniqueID':'id'})
    meta=split(e.dropna(subset=['AgeMature']),['Temp','Clone'])
    widths=(2*meta[meta['sample']=='trait'].groupby('Temp').AgeMature.median()).apply(math.ceil)
    tr=[]; ob=[]
    for i,g in d.groupby('uniqueID'):
        if i not in meta.index:continue
        x=meta.loc[i];env=int(x.Temp);w=int(widths[env]);m=int(x.AgeMature)
        if x['sample']=='test':
            end=x.MortalityEventTime-m
            for j in range(4):
                ob.append((env,i,x.Clone,j,max(0,min(w,end-j*w)),int(x.MortalityEventStatus==1 and j*w<end<=(j+1)*w)))
            continue
        g=g[g.Phase.eq('Ad')].sort_values('Age').copy()
        g['j']=((g.Age-m-1)//w).astype(int)
        stages={}
        for st,h in g.dropna(subset=['AdultStage']).groupby('AdultStage'):
            if h.Moult.iloc[-1]==1 and h.OffspringCounted.notna().all() and h.j.nunique()==1:
                stages[int(st)]=(int(h.j.iloc[0]),sum(h.OffspringCounted))
        for j in range(4):
            h=g[g.j==j];length=h.dropna(subset=['Length'])
            rec=[]
            for st,(w0,v) in stages.items():
                if w0==j and all(k in stages and stages[k][0]==j for k in (st+1,st+2)):
                    rec+=triple([v,stages[st+1][1],stages[st+2][1]])
            a=length.Age.to_numpy();s=length.Length.to_numpy();birth=h.loc[h.OffspringCounted>0,'Age']
            ix=np.unique(np.searchsorted(a,birth,side='right'));ix=ix[ix+1<len(a)]
            tr.append((env,i,j,avg(s),avg(rec),avg(np.log(s[ix+1]/s[ix]))))
    return pd.DataFrame(tr,columns=['env','id','j',*F]),pd.DataFrame(ob,columns=['env','id','clone','j','exposure','death']),widths,meta
def plants():
    with zipfile.ZipFile(Z) as z:
        p=pd.read_csv(z.open('Size and Physiology Data.csv'),sep='\t',encoding='latin1',na_values=['.','. '])
        seeds=pd.read_csv(z.open('Seed Data.csv'),sep='\t',encoding='latin1')
    p=p.rename(columns={'Individual':'id','Competition Treatment':'env'})
    meta=p[p.Month==2].copy()
    meta=meta[meta.Mortality.eq('alive')];meta['block']=meta.Block.str[0]
    meta=split(meta,['env','Age','block'])
    weekmap={}
    for st in [seeds.columns[-1],*seeds.iloc[:,-1].dropna()]:
        wk,endmonth=re.search(r'Week (\d+):.*?[-–](\d+)/',str(st)).groups()
        weekmap[int(wk)]=int(endmonth)-5+1
    tr=[];ob=[]
    for i,g in p[p.Month>=2].groupby('id'):
        if i not in meta.index:continue
        x=meta.loc[i];env=x.env;j=int(x.Age=='old')
        g=g.set_index('Month').sort_index()
        if x['sample']=='test':
            status=int(g.Mortality.eq('dead').any())
            assert status or g.loc[13,'Mortality']=='alive',(i,g.Mortality)
            ob.append((env,i,x.block,j,status))
            continue
        L=g['Total Leaf #'].where(g.Mortality.eq('alive'))
        surface=(L*g['Area (cm^2)']).dropna()
        rec=triple(L.to_numpy())
        months=set(weekmap[k] for k in seeds.loc[seeds.Plant==i,'Week'])
        changes=[np.log(L[t+1]/L[t]) for t in months if t in L and t+1 in L and L[t]>0 and L[t+1]>0]
        tr.append((env,i,j,avg(surface),avg(rec),avg(changes)))
    return pd.DataFrame(tr,columns=['env','id','j',*F]),pd.DataFrame(ob,columns=['env','id','block','j','death']),meta
def predict(tr):
    rows=[]; levels=[]
    for (env,j),g in tr.groupby(['env','j']):
        levels.append(dict(env=env,j=j,G=g.G.median(),R=g.R.mean(),P=g.P.mean(),**{f'n{k}':g[k].count() for k in F}))
    levels=pd.DataFrame(levels)
    for env,g in levels.groupby('env'):
        g=g.set_index('j')
        for j in sorted(g.index)[1:]:
            a,b=g.loc[j-1],g.loc[j]; signs=[];deltas=[]
            for k,eps in zip(F,[np.log(1.05),.10,np.log(1.05)]):
                v=np.log(b[k]/a[k]) if k=='G' else b[k]-a[k];deltas.append(v)
                signs.append('?' if min(a['n'+k],b['n'+k])<3 or not np.isfinite(v) else '+' if v>eps else '-' if v< -eps else '0')
            s=''.join(signs)
            pred='?' if '?' in s or ('+' in s and '-' in s) else 'down' if '+' in s else 'up' if '-' in s else 'level'
            alt='down' if s.count('+')>=2 else 'up' if s.count('-')>=2 else pred
            rows.append(dict(env=env,j=j,signs=s,pred=pred,alt=alt,**dict(zip(F,deltas))))
    return levels,pd.DataFrame(rows)
def wilson(d,n):
    z=norm.ppf(.975);p=d/n
    ctr=(p+z*z/(2*n))/(1+z*z/n);r=z/(1+z*z/n)*math.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return ctr-r,ctr+r
def outcome_plant(o):
    rows=[]
    for env,g in o.groupby('env'):
        a,b=[g[g.j==j].death for j in [0,1]]
        u,v=a.mean(),b.mean();l0,h0=wilson(a.sum(),len(a));l1,h1=wilson(b.sum(),len(b))
        diff=v-u;lo=diff-math.hypot(v-l1,h0-u);hi=diff+math.hypot(h1-v,u-l0)
        rows.append(dict(env=env,j=1,n0=len(a),n1=len(b),D0=a.sum(),D1=b.sum(),E0=len(a),E1=len(b),earlier=u,later=v,effect=diff,lo=lo,hi=hi,direction='up' if lo>0 else 'down' if hi<0 else '?'))
    return pd.DataFrame(rows)
def outcome_daph(o):
    rng=np.random.default_rng(9173);rows=[]
    def ratio(a,b):
        with np.errstate(divide='ignore',invalid='ignore'):return np.asarray(a)/np.asarray(b)
    for env,g in o.groupby('env'):
        boot=np.zeros((4000,4,2));base=np.zeros((4,2));at=np.zeros(4)
        for c,h in g.groupby('clone'):
            arr=h.sort_values(['id','j'])[['death','exposure']].to_numpy().reshape(-1,4,2)
            base+=arr.sum(axis=0);at+=(arr[:,:,1]>0).sum(axis=0)
            counts=rng.multinomial(len(arr),np.full(len(arr),1/len(arr)),size=4000)
            boot+=np.einsum('bi,ijk->bjk',counts,arr)
        rr=ratio(base[:,0],base[:,1]);rb=ratio(boot[:,:,0],boot[:,:,1])
        for j in range(1,4):
            k=j-1;v=ratio(rr[j],rr[k]);bs=ratio(rb[:,j],rb[:,k])
            valid=~np.isnan(bs);lo=hi=np.nan
            if min(base[j,0],base[k,0])>=3 and valid.mean()>=.95:
                lo,hi=np.quantile(bs[valid],[.025,.975],method='inverted_cdf')
            direction='up' if lo>1 else 'down' if hi<1 else '?'
            if min(base[j,0],base[k,0])>=5 and .8<=lo<=hi<=1.25:direction='level'
            rows.append(dict(env=env,j=j,n0=int(at[k]),n1=int(at[j]),D0=base[k,0],D1=base[j,0],E0=base[k,1],E1=base[j,1],earlier=rr[k],later=rr[j],effect=v,lo=lo,hi=hi,direction=direction))
    return pd.DataFrame(rows)
def main():
    dt,do,widths,dm=daph();pt,po,pm=plants()
    tag='swap_' if '--swap' in sys.argv else ''
    files=list(I.glob('Daphnia*.csv'))+[Z]
    print('SHA256',[(f.name,hashlib.sha256(f.read_bytes()).hexdigest()) for f in files])
    for name,tr,o,meta,fx in [('plant',pt,po,pm,outcome_plant),('animal',dt,do,dm,outcome_daph)]:
        assert not set(tr.id)&set(o.id)
        assert set(tr.id)|set(o.id)==set(meta.index)
        lev,pred=predict(tr)
        lev.to_csv(O/(tag+name+'_traits.csv'),index=False)
        pred.to_csv(O/(tag+name+'_predictions.csv'),index=False)
        out=pred.merge(fx(o),on=['env','j'],validate='one_to_one')
        if name=='animal':out['window_days']=out.env.map(widths)
        out.to_csv(O/(tag+name+'_comparison.csv'),index=False)
        print(name,len(meta),tr.id.nunique(),o.id.nunique())
        print(out[['env','j','signs','pred','alt','D0','D1','E0','E1','effect','lo','hi','direction']].round(3).to_string(index=False))
if __name__=='__main__':main()
