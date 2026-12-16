"""Additional transfer checks selected after viewing the Montana results."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from predict import edges, eligible, fit, design, MODELS, group_statistics
from fetch import HERE, TRAIN, TEST

def evaluate(source,target,shared,cache,tag):
    eligible_names = [s for s,g in target.groupby('species') if eligible(g)]
    if not eligible_names:
        return None
    if shared:
        source = source[~source.species.isin(eligible_names)]
    preds = []
    for name in eligible_names:
        g = target[target.species==name]
        train = source[source.species!=name]
        assert not set(train.state)&set(g.state)
        out = g[['state','species','cluster','dt']].copy()
        out['side'],out['young_max'],out['old_min'] = edges(g)
        for model,features in MODELS.items():
            key=(tag,'all' if shared else name,model)
            if key not in cache:
                cache[key] = (len(train),fit(train,features))
            coef = cache[key][1]
            out[model] = -np.expm1(-g.dt.to_numpy()*np.exp(design(g,features)@coef))
        preds.append(out)
    return group_statistics(pd.concat(preds),target.y,tag)

def main(folder):
    t = pd.read_csv(folder/'reserve16.csv')
    t['log_diameter'] = np.log(t.DIA)
    t['log_age'] = np.log(t.age)
    t['crown'] = t.CR/100
    dev = t[t.state.isin(TRAIN)]
    cache = {}
    results = [evaluate(dev,t[t.state.isin(TEST)],True,cache,'shared')]
    for state in TRAIN:
        result = evaluate(dev[dev.state!=state],dev[dev.state==state],False,cache,state)
        if result is not None:
            results.append(result)
    rows = pd.concat([r[0] for r in results])
    rows.to_csv(HERE/'replication.csv',index=False)
    pd.concat([r[1] for r in results]).to_csv(HERE/'replication_scores.csv',index=False)
    pd.DataFrame([dict(window=tag,species=name,model=m,n_train=n,
                       **dict(zip(['intercept']+MODELS[m],coef)))
                  for (tag,name,m),(n,coef) in cache.items()]).to_csv(HERE/'replication_coefficients.csv',index=False)
    for k,g in [('shared',rows[rows.window=='shared']),('other',rows[rows.window!='shared'])]:
        print(k,len(g),g.species.nunique(),g.n.sum())
        for m in ['age','reserve','environment']:
            v=g[m+'_delta']
            print(m,sum(v*g.delta>0),abs(v-g.delta).mean(),g[m+'_loss'].mean())
        print('zero',g.delta.abs().mean())

if __name__ == '__main__':
    main(Path(sys.argv[1]))

