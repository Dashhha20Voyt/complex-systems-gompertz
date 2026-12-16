"""Additional age contrasts, random groupings and sensitivity to measurement spacing."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from analysis import ROOT, BASE, HISTORY, fit, losses, splits, evaluate

def mouse_sensitivity(m):
    g = m[m['sample']=='repeat'].copy()
    baseline = ['age','mean']
    g['raw_damage'] = g.damage*g.gap/90
    g['raw_recovery'] = g.recovery*g.gap/90
    models = dict(base=baseline,raw=baseline+['raw_damage','raw_recovery'],
                  log_rates=baseline+['log_damage','log_recovery'],
                  rates=baseline+['damage','recovery'])
    for k in ['damage','recovery']:
        g['log_'+k] = np.log1p(100*g[k])
    rows = []
    for split in ['facility','strain']:
        for name,frame,penalty in [('all',g,1.),('at_least_45_days',g[g.gap>=45],1.),('ridge10',g,10.)]:
            rows.extend(evaluate(split+'_'+name,frame,split,models,penalty)[2])
    pd.DataFrame(rows).to_csv(ROOT/'sensitivity.csv',index=False)

def random_groups(m):
    from mammals import ITEMS, MODULES
    rng = np.random.default_rng(411)
    cuts = np.cumsum([len(x) for x in MODULES.values()])[:-1]
    result = []
    for key,g in m.groupby('sample'):
        g = g.copy()
        sets = list(splits(g,'facility'))
        train_test = [(train.index,test.index) for _,train,test in sets]
        for j in range(101):
            columns = ITEMS if j==0 else rng.permutation(ITEMS)
            groups = np.split(np.array(columns),cuts)
            for i,cols in enumerate(groups):
                g['m'+str(i)] = g[list(cols)].mean(axis=1)
            names = ['m'+str(i) for i in range(len(groups))]
            g['max_group'] = g[names].max(axis=1)
            for model,features in [('groups',['age']+names),('worst',['age','mean','max_group'])]:
                total = 0.
                for train,test in train_test:
                    H,_ = fit(g.loc[train],g.loc[test],features)
                    total += losses(H,g.loc[test,'y'].to_numpy())[0].sum()
                result.append(dict(sample=key,model=model,draw=j,loss=total/len(g)))
    pd.DataFrame(result).to_csv(ROOT/'random_groups.csv',index=False)

def contrasts(g,block,models,age_col,sample):
    g = g.copy()
    for _,train,test in splits(g,block):
        for model,features in models.items():
            H,_ = fit(train,test,features)
            g.loc[test.index,'p_'+model] = -np.expm1(-H)
    g = g[g.p_base.notna()&g[age_col].between(1,998)] if block=='state' else g[g.p_base.notna()]
    groups = g.groupby(['state','species']) if block=='state' else [('all',g)]
    rows = []
    for name,v in groups:
        a,b = v[age_col].quantile([1/3,2/3])
        l,h = v[v[age_col]<=a],v[v[age_col]>=b]
        if len(v)<100 or min(len(l),len(h))<25 or a>=b or v.cluster.nunique()<5:
            continue
        row = dict(sample=sample,group=str(name),n=len(v),young_max=a,old_min=b,
                   observed=100*(h.y.mean()-l.y.mean()))
        for model in models:
            row[model] = 100*(h['p_'+model].mean()-l['p_'+model].mean())
        rows.append(row)
    return rows

def age_comparison(folder,m):
    t = pd.read_csv(folder/'forest17.csv')
    rows = []
    for k,x in [('history',HISTORY),('stems',['log_stems'])]:
        rows.extend(contrasts(t[t['sample']==k],'state',dict(base=BASE,extra=BASE+x),'TOTAGE','tree_'+k))
    h = pd.read_csv(folder/'humans17.csv')
    base = ['age','male','total']
    rows.extend(contrasts(h,'cycle',dict(base=base,extra=base+['asymmetry']),'age','human'))
    g = m[m['sample']=='repeat'].copy()
    for k in ['damage','recovery']:
        g['raw_'+k] = g[k]*g.gap/90
    base = ['age','mean']
    rows.extend(contrasts(g,'facility',dict(base=base,extra=base+['damage','recovery'],
                            raw=base+['raw_damage','raw_recovery']),'age','mouse'))
    pd.DataFrame(rows).to_csv(ROOT/'age_contrasts.csv',index=False)

if __name__=='__main__':
    folder = Path(sys.argv[1])
    m = pd.read_csv(folder/'mice17.csv')
    mouse_sensitivity(m)
    age_comparison(folder,m)
    random_groups(m)

