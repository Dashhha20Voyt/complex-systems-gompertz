from prepare import *
O=Path(__file__).resolve().parent
rng=np.random.default_rng(2109)
a=pd.read_csv(D/'pine21.csv')
assert a.groupby('old').y.sum().tolist()==[686,92]
assert a.groupby('old').size().tolist()==[4340,1172]
labels={10:'insects',20:'disease',30:'fire',50:'weather',60:'vegetation',70:'other',80:'management'}
for k,n in labels.items():a[n]=(a.y.eq(1)&a.AGENTCD_end.eq(k)).astype(int)
assert (a[list(labels.values())].sum(axis=1)==a.y).all()
a['remaining']=a.y-a.management
a['unclassified_excluded']=a.remaining-a.other
a['remaining_no_fire']=a.remaining-a.fire
a['unit']=1.
a['period']=a['plot']+'_'+a.MEASYEAR.astype(str)+'_'+a.MEASYEAR_end.astype(str)+'_'+a.dt.astype(str)
h=pd.concat([human(c) for c in 'GH'],ignore_index=True)
assert h.groupby('old').y.sum().tolist()==[26,155]
h['unit']=1.
rows=[]
def summarize(g,tag,fields,weight='unit'):
    assert (g[weight]>0).all()
    total=[]
    for old,v in g.groupby('old',sort=True):
        z=v[fields].astype(float).mul(v[weight],axis=0)
        z['weight']=v[weight]
        total.append(z.groupby(v['plot']).sum())
    ids=total[0].index.union(total[1].index)
    values=np.stack([z.reindex(ids,fill_value=0).to_numpy() for z in total],axis=1)
    def rates(m):return m[...,:-1]/m[...,[-1]]
    means=rates(values.sum(0))
    diffs=[]
    for _ in range(100):
        weights=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=100)
        t=rates((weights@values.reshape(len(ids),-1)).reshape(100,2,-1))
        diffs.append(t[:,1]-t[:,0])
    l,u=np.quantile(np.concatenate(diffs),[.025,.975],axis=0)
    for j,f in enumerate(fields):
        rows.append(dict(sample=tag,cause=f,plots=len(ids),people_or_trees=len(g),young=means[0,j],old=means[1,j],
             diff=means[1,j]-means[0,j],lo=l[j],hi=u[j]))
fields=['y',*labels.values(),'remaining','unclassified_excluded','remaining_no_fire']
summarize(a,'all',fields)
for col in ['plot','period']:
    g=a[a.groupby(col).old.transform('nunique')==2].copy()
    g['equal']=1/g.groupby([col,'old']).y.transform('size')
    print(col,g[col].nunique(),g.groupby('old').size().to_list())
    summarize(g,col,fields,'equal')
    if col=='period':
        clean=g[g.groupby(col).management.transform('max')==0]
        print('no 80 in selected pairs',clean.period.nunique())
        summarize(clean,'period_no_recorded_80',fields,'equal')
summarize(h,'NHANES',['y','heart','other'])
summarize(h,'NHANES_weighted',['y','heart','other'],'WTMEC2YR')
r=pd.DataFrame(rows)
r.to_csv(O/'contrasts.csv',index=False)
bounds=[]
for k,g in r[r['sample'].isin(['all','plot','period'])].groupby('sample'):
    z=g.set_index('cause')
    assert np.isclose(z.loc[list(labels.values()),'diff'].sum(),z.at['y','diff'])
    # Only for a hypothetical removal of code 80 keeping other individuals unchanged.
    bounds.append(dict(sample=k,fraction=z.at['management','diff']/z.at['y','diff'],
        low=z.at['remaining','old']-z.at['y','young'],high=z.at['y','old']-z.at['remaining','young']))
pd.DataFrame(bounds).to_csv(O/'bounds.csv',index=False)
print(pd.DataFrame(bounds).round(5).to_string(index=False))
print(r[(r['sample']=='all')|r.cause.isin(['y','remaining','management','heart'])].round(5).to_string(index=False))

