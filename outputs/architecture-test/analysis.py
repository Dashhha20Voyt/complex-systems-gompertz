"""Out-of-group comparisons of current state, configuration and observed history."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
MODULES = ['coat','movement','eyes','body','respiration']
HISTORY = ['ld_gain','ld_loss','crown_gain','crown_loss']
BASE = ['ld','crown']

def fit(train,test,features,penalty=1.):
    """Annual or unit-window intensity, complementary log-log binomial likelihood."""
    a = train[features].to_numpy(float)
    mu = a.mean(axis=0)
    scale = a.std(axis=0)
    scale[scale==0] = 1.
    X = np.ascontiguousarray(np.column_stack([np.ones(len(a)),(a-mu)/scale]))
    y = train.y.to_numpy(float)
    dt = train.dt.to_numpy(float)
    def objective(b):
        eta = X@b+np.log(dt)
        H = np.exp(np.clip(eta,-600,300))
        q = -np.expm1(-H)
        loss = np.where(y,-np.log(q),H)
        grad = X.T@(H*(1-y/q))
        grad[1:] += penalty*b[1:]
        return (loss.sum()+.5*penalty*(b[1:]@b[1:]))/len(y),grad/len(y)
    init = np.r_[np.log((y.sum()+.5)/dt.sum()),np.zeros(len(features))]
    best = minimize(objective,init,method='L-BFGS-B',jac=True,options={'ftol':1e-14,'gtol':1e-8,'maxls':60})
    if not best.success:
        raise RuntimeError(best.message)
    w = best.x[1:]/scale
    intercept = best.x[0]-w@mu
    H = test.dt.to_numpy()*np.exp(intercept+test[features].to_numpy(float)@w)
    return H,dict(intercept=intercept,**dict(zip(features,w)))

def splits(g,block):
    if block=='state':
        for (state,species),test in g.groupby(['state','species']):
            if len(test)>=100 and test.cluster.nunique()>=10:
                train = g[(g.state!=state)&(g.species!=species)]
                yield state+' / '+species,train,test
    else:
        for name,test in g.groupby(block):
            yield str(name),g[g[block]!=name],test

def losses(H,y):
    p = -np.expm1(-H)
    return np.where(y,-np.log(p),H),(p-y)**2,p

def evaluate(name,g,block,models,penalty=1.):
    folds,coefs,clusters = [],[],[]
    for key,train,test in splits(g,block):
        assert len(train.index.intersection(test.index))==0
        y = test.y.to_numpy()
        v = pd.DataFrame({'cluster':test.cluster.to_numpy(),'n':1.,'y':y})
        row = dict(sample=name,fold=key,n=len(test),events=int(y.sum()),n_train=len(train))
        for model,features in models.items():
            H,coef = fit(train,test.drop(columns='y'),features,penalty)
            coefs.append(dict(sample=name,fold=key,model=model,**coef))
            loss,brier,p = losses(H,y)
            v[model] = loss
            v[model+'_brier'] = brier
            v[model+'_prob'] = p
            row[model] = loss.mean()
            row[model+'_brier'] = brier.mean()
            row[model+'_prob'] = p.mean()
        folds.append(row)
        clusters.append(v.groupby('cluster').sum())
    return folds,coefs,summarize(name,clusters,list(models),block=='state')

def summarize(name,groups,models,macro):
    """Common exponential cluster weights within a sample. Condition on fitted predictors."""
    union = pd.Index(sorted(set().union(*(set(c.index) for c in groups))))
    positions = [union.get_indexer(c.index) for c in groups]
    rng = np.random.default_rng(4517)
    values = []
    arrays = [c.to_numpy() for c in groups]
    for j in range(31):
        w = np.ones((1,len(union))) if j==0 else rng.exponential(size=(50,len(union)))
        totals = [w[:,pos]@arr for pos,arr in zip(positions,arrays)]
        if macro:
            value = sum(t/t[:,[0]] for t in totals)/len(totals)
        else:
            total = sum(totals)
            value = total/total[:,[0]]
        values.append(value)
    s = pd.DataFrame(np.vstack(values),columns=groups[0].columns)
    rows = []
    for model in models:
        delta = s[model]-s['base']
        lo,hi = delta.iloc[1:].quantile([.025,.975])
        wins = sum(c[model].sum()<c['base'].sum() for c in groups)
        rows.append(dict(sample=name,model=model,n=int(sum(c.n.sum() for c in groups)),
            events=int(sum(c.y.sum() for c in groups)),clusters=len(union),folds=len(groups),
            observed=s.y.iloc[0],predicted=s[model+'_prob'].iloc[0],loss=s[model].iloc[0],
            brier=s[model+'_brier'].iloc[0],delta=delta.iloc[0],lo=lo,hi=hi,wins=wins))
    return rows

def mouse_models(repeat):
    models = {'base':['age','mean'],'worst':['age','mean','worst'],'groups':['age']+MODULES}
    if repeat:
        models['history'] = ['age','mean','damage','recovery']
        models['combined'] = ['age']+MODULES+['damage','recovery']
    return models

def jobs(folder):
    t = pd.read_csv(folder/'forest17.csv')
    for sample,extra in [('history',HISTORY),('stems',['log_stems'])]:
        g = t[t['sample']==sample].copy()
        models = {'base':BASE,sample:BASE+extra}
        if sample=='history':
            g['past_ld'] = (g.ld_gain-g.ld_loss)*g.gap
            g['past_cr'] = (g.crown_gain-g.crown_loss)*g.gap
            models['signed'] = BASE+['past_ld','past_cr']
            models['diameter_only_change'] = BASE+HISTORY[:2]
            models['crown_only_change'] = BASE+HISTORY[2:]
        yield 'tree_'+sample,g,'state',models
    h = pd.read_csv(folder/'humans17.csv')
    yield 'human',h,'cycle',dict(base=['age','male','total'],asymmetry=['age','male','total','asymmetry'],
                                weak=['age','male','weak'],strong=['age','male','strong'])
    m = pd.read_csv(folder/'mice17.csv')
    for sample,g in m.groupby('sample'):
        for split in ['facility','strain']:
            yield 'mouse_'+sample+'_'+split,g,split,mouse_models(sample=='repeat')

def main(folder):
    folds,coef,scores = [],[],[]
    for name,g,block,models in jobs(folder):
        rows,parameters,summary = evaluate(name,g,block,models)
        folds.extend(rows)
        coef.extend(parameters)
        scores.extend(summary)
        print(name,summary[0]['n'],len(rows),flush=True)
    for name,rows in [('folds',folds),('coefficients',coef),('scores',scores)]:
        pd.DataFrame(rows).to_csv(ROOT/(name+'.csv'),index=False)

if __name__=='__main__':
    main(Path(sys.argv[1]))

