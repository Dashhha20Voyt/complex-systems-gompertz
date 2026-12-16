"""Forecast on new species in new states. Outcome labels are read only for fitting or scoring."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import rankdata
from fetch import TRAIN, TEST, HERE

MODELS = {
    'constant': [],
    'age': ['log_age'],
    'reserve': ['log_diameter','crown'],
    'environment': ['log_diameter','crown','standing']
}

def edges(frame):
    low, high = frame.age.quantile([1/3,2/3])
    return np.where(frame.age<=low,-1,np.where(frame.age>=high,1,0)),low,high

def eligible(frame):
    side,low,high = edges(frame)
    return (len(frame)>=100 and frame.cluster.nunique()>=10 and low<high
            and min(sum(side==-1),sum(side==1))>=25)

def design(frame, features):
    return np.column_stack((np.ones(len(frame)),frame[features].to_numpy()))

def fit(train, features):
    X = design(train,features)
    time = train.dt.to_numpy()
    death = train.y.to_numpy()
    def objective(coef):
        H = time*np.exp(X@coef)
        q = -np.expm1(-H)
        loss = np.where(death,-np.log(q),H)
        grad = H*(1-death/q)
        return loss.mean(), X.T@grad/len(train)
    limits = {'log_age':(None,None),'log_diameter':(None,0),'crown':(None,0),'standing':(0,None)}
    result = minimize(objective,np.r_[-4.,np.zeros(len(features))],jac=True,method='L-BFGS-B',
        bounds=[(None,None)]+[limits[x] for x in features],options={'ftol':1e-14,'gtol':1e-9})
    if not result.success:
        raise RuntimeError(result.message)
    return result.x

def forecast(train, baseline, tag):
    results, parameters = [],[]
    assert 'y' not in baseline and not set(train.state)&set(baseline.state)
    for name,target in baseline.groupby('species'):
        if not eligible(target):
            continue
        source = train[train.species!=name]
        assert name not in set(source.species)
        result = target[['state','cluster','species','dt']].copy()
        result['side'],result['young_max'],result['old_min'] = edges(target)
        for model,features in MODELS.items():
            coef = fit(source,features)
            result[model] = -np.expm1(-target.dt.to_numpy()*np.exp(design(target,features)@coef))
            parameters.append(dict(window=tag,species=name,model=model,n_train=len(source),
                **dict(zip(['intercept']+features,coef))))
        results.append(result)
    return pd.concat(results), parameters

def group_statistics(pred, y, tag):
    frame = pred.join(y,validate='1:1')
    assert frame.y.notna().all()
    summary, cluster_parts = [], []
    for name,g in frame.groupby('species'):
        z = pd.DataFrame(index=g.index)
        z['n'] = 1.
        for side,k in [(-1,'young'),(1,'old')]:
            z[k] = (g.side==side).astype(float)
            for m in ['y']+list(MODELS):
                z[m+'_'+k] = g[m]*z[k]
        for m in MODELS:
            z[m+'_loss'] = np.where(g.y,-np.log(g[m]),-np.log1p(-g[m]))
            z[m+'_risk'] = g[m]
        z['events'] = g.y
        c = z.groupby(g.cluster).sum()
        cluster_parts.append((name,c))
        row = dict(window=tag,species=name,states=' '.join(sorted(g.state.unique())),
                   n=len(g),plots=len(c),events=int(g.y.sum()),observed=g.y.mean(),
                   young_max=g.young_max.iloc[0],old_min=g.old_min.iloc[0])
        for k in ['young','old']:
            row[k+'_n'] = int(z[k].sum())
            row[k+'_risk'] = z['y_'+k].sum()/z[k].sum()
            row[k+'_years'] = g.dt[z[k]==1].mean()
        summary.append(row)
    rng = np.random.default_rng(20261208)
    all_clusters = pd.Index(sorted(set().union(*(set(c.index) for _,c in cluster_parts))))
    # Shared random plot weights preserve dependence between species on the same plot.
    totals = [np.zeros((1501,len(c.columns))) for _,c in cluster_parts]
    for start in range(0,1500,50):
        weights = rng.exponential(size=(50,len(all_clusters)))
        for out,(_,c) in zip(totals,cluster_parts):
            out[start+1:start+51] = weights[:,all_clusters.get_indexer(c.index)]@c.to_numpy()
    scores = []
    for row,out,(_,c) in zip(summary,totals,cluster_parts):
        out[0] = c.sum().to_numpy()
        v = pd.DataFrame(out,columns=c.columns)
        def delta(m):
            return 100*(v[m+'_old']/v.old-v[m+'_young']/v.young)
        truth = delta('y')
        row['delta'] = truth.iloc[0]
        row['lo'],row['hi'] = np.quantile(truth.iloc[1:],[.025,.975])
        metrics = {'zero_error':abs(truth)}
        for m in MODELS:
            d = delta(m)
            row[m+'_delta'] = d.iloc[0]
            row[m+'_risk'] = (v[m+'_risk']/v.n).iloc[0]
            metrics[m+'_loss'] = v[m+'_loss']/v.n
            metrics[m+'_error'] = abs(d-truth)
            metrics[m+'_correct'] = (np.sign(d)==np.sign(truth)).astype(float)
            metrics[m+'_calibration_error'] = 100*abs(v[m+'_risk']-v.events)/v.n
            row[m+'_loss'] = metrics[m+'_loss'].iloc[0]
        scores.append(pd.DataFrame(metrics))
    pooled = sum(scores)/len(scores)
    for m in ['age','reserve','constant']:
        for metric in ['loss','error']:
            pooled['environment_minus_'+m+'_'+metric] = pooled['environment_'+metric]-pooled[m+'_'+metric]
    pooled['environment_minus_zero_error'] = pooled.environment_error-pooled.zero_error
    metrics = pd.DataFrame({'estimate':pooled.iloc[0], 'lo':pooled.iloc[1:].quantile(.025),
                            'hi':pooled.iloc[1:].quantile(.975)}).rename_axis('metric').reset_index()
    metrics['window'] = tag
    return pd.DataFrame(summary),metrics

def main(folder):
    t = pd.read_csv(folder/'reserve16.csv')
    t['log_diameter'] = np.log(t.DIA)
    t['log_age'] = np.log(t.age)
    t['crown'] = t.CR/100
    params,rows,scores = [],[],[]
    for tag,a,b in [('main',8,12),('narrow',9.5,10.5)]:
        subset = t[t.dt.between(a,b)]
        train = subset[subset.state.isin(TRAIN)]
        test = subset[subset.state.isin(TEST)]
        pred,coef = forecast(train,test.drop(columns='y'),tag)
        params.extend(coef)
        result,metrics = group_statistics(pred,test.y,tag)
        rows.append(result)
        scores.append(metrics)
        print(tag,len(result),result.n.sum(),flush=True)
    pd.DataFrame(params).to_csv(HERE/'coefficients.csv',index=False)
    pd.concat(rows).to_csv(HERE/'forecasts.csv',index=False)
    pd.concat(scores).to_csv(HERE/'scores.csv',index=False)

if __name__ == '__main__':
    main(Path(sys.argv[1]))

