"""Paired order test. Outcomes never enter selection of pairs."""
from pathlib import Path
import numpy as np,pandas as pd,sys
D=Path(sys.argv[1])
O=Path(__file__).resolve().parent
r=np.random.default_rng(18091)
rows=[]
def test(label,d,keys,delta):
    assert d[['cluster','age','z','y']+keys].notna().all().all()
    # Enumerate directed pairs only within matched strata, once.
    arrays=[]
    for _,g in d.groupby(['cluster']+keys,sort=False):
        if len(g)<2:continue
        age=g.age.to_numpy()
        i,j=np.where(age[:,None]-age[None,:]>=delta/2-1e-10)
        if not len(i):continue
        z=g.z.to_numpy()
        diff=np.round(z[i]-z[j],9)
        k=diff>=0
        if not k.any():continue
        arrays.append(pd.DataFrame(dict(cluster=g.cluster.iloc[0],old=g.index.values[i[k]],young=g.index.values[j[k]],
            gap=(age[i]-age[j])[k],gain=diff[k],a=g.y.to_numpy()[i[k]],b=g.y.to_numpy()[j[k]])))
    v=pd.concat(arrays)
    for mult,mode in [(1,'weak'),(1,'equal'),(1,'strict'),(.5,'weak'),(2,'weak')]:
        u=v[v.gap>=delta*mult-1e-10]
        if mode=='equal':u=u[u.gain==0]
        if mode=='strict':u=u[u.gain>0]
        if not len(u):continue
        h=u.assign(diff=u.a-u.b).groupby('cluster').agg(n=('a','size'),t=('diff','sum'))
        m=len(h)
        L=U=np.nan
        if m>=10:
            b=h.to_numpy()
            vals=[]
            for _ in range(100):
                t=b[r.integers(m,size=(200,m))].sum(axis=1)
                vals.extend(t[:,1]/t[:,0])
            L,U=np.quantile(vals,[.025,.975])
        rows.append(dict(group=label,mode=mode,mult=mult,pairs=len(u),units=len(np.union1d(u.old,u.young)),
            clusters=m,old=u.a.mean(),young=u.b.mean(),diff=u.a.mean()-u.b.mean(),lo=L,hi=U,
            equal_cluster=(h.t/h.n).mean(),max_share=h.n.max()/len(u)))
h=pd.read_csv(D/'humans17.csv')
test('human',h.assign(z=h.total),['cycle','male'],10)
m=pd.read_csv(D/'mice18.csv').query("sample=='first'")
test('mouse',m.assign(z=-m['mean']),['sex','strain','facility'],90/365.25)
t=pd.read_csv(D/'reserve16.csv')
t=t[t.state.isin('AZ UT NV NM CO ID WY MT'.split())]
test('tree',t.assign(z=t.CR),['SPCD','MEASYEAR','dt'],20)
a=pd.DataFrame(rows)
a.to_csv(O/'pairs.csv',index=False)
print(a.round(4).to_string(index=False))

