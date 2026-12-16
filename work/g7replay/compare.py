from shape import *
z=pd.read_csv(O/'matrices.csv')
def run():
 rows=[]
 for r in z[(z.t==5)&(z.kind=='Individual')&(z.n>=2)].itertuples():
  S=np.array(json.loads(r.survival))
  for mode,A in [('all',S),('uniform',S.mean(1,keepdims=True))]:
   g,w=envelope(A),envelope(A,True)
   for eps in [.01,.02,.05]:
    a,b=interval(g,eps,.25);c,d=interval(w,eps,.25)
    exp=max(map(abs,g(1.)))<=eps+1e-12
    label='constant' if exp else 'both' if np.isfinite(a+c) else 'G' if np.isfinite(a) else 'W' if np.isfinite(c) else 'neither'
    rows.append(dict(id=r.id,species=r.species,form=r.form,db=r.db,mode=mode,eps=eps,gLow=a,gHigh=b,wLow=c,wHigh=d,label=label))
 t=pd.DataFrame(rows);t.to_csv(O/'comparison.csv',index=False)
 print(pd.crosstab([t.db,t['mode'],t.eps],t.label))
 m=t[(t.db=='plant')&(t['mode']=='all')&(t.eps==.02)]
 print(pd.crosstab(m.label,[m.gLow>1,m.wLow>1]));print(m[m.form=='Tree'].label.value_counts())
 print(m[m.label=='G'].head(10).to_string(index=False))
if __name__=='__main__':run()
