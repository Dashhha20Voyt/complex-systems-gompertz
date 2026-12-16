"""Independent checks for report numbers, using local prepared files only."""
from pathlib import Path
import pandas as pd,numpy as np,sys,itertools,hashlib,sqlite3
O=Path(__file__).resolve().parent
D=Path(sys.argv[1])
def read(k):return pd.read_csv(O/(k+'.csv'))
def concord(x,y):
    return np.mean([.5-.5*np.sign((x[i]-x[j])*(y[i]-y[j])) for i,j in itertools.combinations(range(len(x)),2)])
s=read('species')
f=read('sites')
b=read('scores')
assert len(s)==22 and s.n.sum()==2947 and s['sum'].sum()==158
for d,col,y,g,k in [(s,'HSM_MPa','q','CR','M'),(f,'HSM_p50','q','Amazon','M'),(f,'HSM_p88','q','Amazon','H88'),(s.dropna(subset=['change']),'HSM_MPa','change','change','M')]:
    assert abs(concord(list(d[col]),list(d[y]))-b[(b['sample']==g)&(b.score==k)].C.iloc[0])<1e-10
assert hashlib.sha256((O/'Order.lean').read_bytes()).hexdigest() in (O/'lean-check.txt').read_text()
assert 'Exit 0' in (O/'lean-check.txt').read_text()
db=sqlite3.connect(':memory:')
r=read('pairs')
for group,file,fields,test in [
 ('tree','reserve16','cluster,SPCD,MEASYEAR,dt,CR','a.age-b.age>=20'),
 ('human','humans17','cluster,cycle,male,total','a.age-b.age>=10'),
 ('mouse','mice18','cluster,sex,strain,facility,mean','(a.age-b.age)*365.25>=89.999999')]:
    t=pd.read_csv(D/(file+'.csv'))
    if group=='tree':t=t[t.state.isin('AZ UT NV NM CO ID WY MT'.split())]
    if group=='mouse':t=t[t['sample']=='first']
    for col in ['total','mean']:
        if col in t:t[col]=t[col].round(9)
    t[fields.split(',')+['age','y']].to_sql('obs',db,index=False,if_exists='replace')
    z=db.execute('SELECT count(*), avg(a.y-b.y) FROM obs a JOIN obs b USING ('+fields+') WHERE '+test).fetchone()
    v=r[(r.group==group)&(r['mode']=='equal')].iloc[0]
    assert z[0]==v.pairs and abs(z[1]-v['diff'])<1e-10,(group,z)
    print(group,z)
assert read('diameter').pairs.tolist()==[1838,298,92,19]
print('Checks passed')

