"""Additional test of a common stress exponent on relative incidence across taxa."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from scipy.stats import rankdata
from fetch import HERE, TRAIN, TEST
from predict import edges, eligible

def sample(frame, vulnerability):
    side = edges(frame)[0]
    return pd.DataFrame(dict(side=side, y=frame.y.to_numpy(),
        reserve=(rankdata(vulnerability)-.5)/len(frame),
        age=(rankdata(frame.age)-.5)/len(frame)))

def exponent(groups,variable):
    # Conditional score of the identity of an event drawn from the cohort.
    # An equal weight per group prevents domination by large species samples.
    stats = []
    for frame in groups.values():
        x = frame[variable].to_numpy()
        if frame.y.sum():
            stats.append((x,x[frame.y.to_numpy()==1].mean()))
    def loss(theta):
        return np.mean([logsumexp(theta*x)-np.log(len(x))-theta*cases for x,cases in stats])
    solution = minimize_scalar(loss,method='bounded',bounds=(0,30),options={'xatol':1e-10})
    assert solution.success and solution.x<29.99
    return 0. if solution.x<1e-6 else solution.x

def evaluate(source, target, label, variable):
    theta = 0. if variable=='constant' else exponent(source,variable)
    for name,g in target.items():
        assert name not in source
        older = g.side.to_numpy()==1
        younger = g.side.to_numpy()==-1
        x = np.zeros(len(g)) if variable=='constant' else g[variable].to_numpy()
        weights = np.exp(theta*x)
        share = weights[older].sum()/(weights[older].sum()+weights[younger].sum())
        ratio = weights[older].mean()/weights[younger].mean()
        max_mean = weights.mean()/weights.max()
        # Outcomes enter only the evaluation below.
        y = g.y.to_numpy()
        events = y[older|younger].sum()
        actual = y[older].sum()/events if events else np.nan
        score = -actual*np.log(share)-(1-actual)*np.log1p(-share)
        yield dict(transfer=label,species=name,model=variable,theta=theta,n=len(g),
                   events_extremes=events,predicted_share=share,observed_share=actual,
                   predicted_ratio=ratio,observed_young=y[younger].mean(),observed_old=y[older].mean(),
                   max_mean=max_mean,observed_mean=y.mean(),loss=score)

def forests(t,states):
    return {name:sample(g,-g.CR) for name,g in t[t.state.isin(states)].groupby('species') if eligible(g)}

def main(folder):
    d = pd.read_csv(folder/'analysis16_mammals.csv',low_memory=False,dtype={'id':str})
    m = d[d.domain=='mouse'].sort_values(['id','age']).drop_duplicates('id')
    mouse = {'mouse':sample(m,m.x)}
    human = {'human_'+str(k):sample(g,g.x) for k,g in d[d.domain=='human'].groupby('sex')}
    t = pd.read_csv(folder/'reserve16.csv')
    old = forests(t,TRAIN)
    new = forests(t,TEST)
    comparisons = [(mouse,human,'mouse_to_human'),(human,mouse,'human_to_mouse'),
                   (mouse|human,new,'mammals_to_trees'),(old,mouse|human,'trees_to_mammals')]
    rows = []
    for source,target,label in comparisons:
        for variable in ['constant','age','reserve']:
            rows.extend(evaluate(source,target,label,variable))
    result = pd.DataFrame(rows)
    result.to_csv(HERE/'transfer.csv',index=False)
    print(result.groupby(['transfer','model'])[['theta','loss']].mean().round(5))

if __name__ == '__main__':
    main(Path(sys.argv[1]))

