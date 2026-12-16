"""Within-colony pairs and out-of-colony prediction of multiple branch damage."""
import numpy as np,pandas as pd
from scipy.special import betaln,expit
from scipy.optimize import minimize
from scipy.stats import binom,betabinom
from pathlib import Path
D=Path(__file__).resolve().parent
a=pd.read_csv(D/'branches.csv')
a['classified']=a.nv_to_nv+a.nv_to_nh+a.nv_to_hy
a['bad']=a.nv_to_nh+a.nv_to_hy
records=[];scores=[]
for rule in ['classified','include_loss','balanced_only']:
    v=a[a.classified<=a['Total nv']].copy()
    if rule=='balanced_only':v=v[v.classified==v['Total nv']].copy()
    v['n']=v['Total nv'] if rule=='include_loss' else v.classified
    v['k']=v.n-v.nv_to_nv
    assert (v.n>=2).all() and (v.k>=0).all()
    for by in ['Year','Impact','Size']:
        v['stratum']=0 if by=='Year' else v.groupby('Year')[by].transform(lambda x:pd.qcut(x,4,labels=False,duplicates='drop'))
        den=joint=expected=0
        for _,h in v.groupby(['Year','stratum']):
            N=h.n.sum();K=h.k.sum();pairs=(h.n*(h.n-1)/2).sum()
            den+=pairs;joint+=(h.k*(h.k-1)/2).sum()
            expected+=pairs*K*(K-1)/(N*(N-1))
        records.append(dict(rule=rule,by=by,rows=len(v),colonies=v.Coral.nunique(),branch_intervals=v.n.sum(),events=v.k.sum(),pairs=den,joint=joint,expected=expected,ratio=joint/expected))
    for row in v.itertuples():
        tr=v[(v.Year==row.Year)&(v.Coral!=row.Coral)]
        n=tr.n.to_numpy();k=tr.k.to_numpy()
        def obj(z):
            b,c=np.exp(z)
            return -(betaln(k+b,n-k+c)-betaln(b,c)).sum()
        fits=[minimize(obj,x,method='L-BFGS-B',bounds=[(-10,14)]*2) for x in [[-1,3],[0,2],[2,6]]]
        best=min(fits,key=lambda f:f.fun)
        b,c=np.exp(best.x);p=k.sum()/n.sum()
        for level in [.05,.1,.2]:
            cut=int(np.ceil(level*row.n));truth=int(row.k>=cut)
            scores.append(dict(rule=rule,colony=row.Coral,year=row.Year,n=row.n,k=row.k,level=level,actual=truth,independent=binom.sf(cut-1,row.n,p),shared=betabinom.sf(cut-1,row.n,b,c),matched_mean=binom.sf(cut-1,row.n,b/(b+c)),rho=1/(1+b+c)))
pd.DataFrame(records).to_csv(D/'coral_pairs.csv',index=False)
s=pd.DataFrame(scores);s.to_csv(D/'coral_scores.csv',index=False)
for model in ['independent','shared','matched_mean']:s[model+'_brier']=(s[model]-s.actual)**2
print(pd.DataFrame(records).round(3).to_string(index=False))
print(s[s.level==.1].groupby('rule')[['actual','independent','shared','independent_brier','shared_brier','matched_mean_brier']].mean().to_string())

