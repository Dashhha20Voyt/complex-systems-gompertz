"""Reproduce the two post-hoc diagnostics. Run with python diagnose_orders.py."""
from itertools import combinations
import numpy as np
import pandas as pd
from check import OUT, individuals
from trees import crown_state


def monkeyflower():
    ranks = pd.read_csv(OUT/'rank_scores.csv').query("sample == 'tagged'")
    auc = ranks.pivot(index=['site','year'], columns='model', values='auc')
    names = ['small nonflowering','large nonflowering','small flowering','large flowering']
    size_risk = [1,0,1,0]
    levels = pd.read_csv(OUT.parent/'stage-risk-transfer/levels.csv').query("source == 'tagged'")
    cells = []
    for (site,year), reference in auc.iterrows():
        g = levels[(levels.site==site)&(levels.year==year)].set_index('name').reindex(names)
        deaths = (g.n1*g.obs).fillna(0).round().to_numpy()
        survivors = g.n1.fillna(0).to_numpy()-deaths
        terms = []
        for i,j in combinations(range(4),2):
            change = g.pred.iloc[i]-g.pred.iloc[j]
            donor = np.sign(change) if abs(change)>1e-10 else 0
            structural = np.sign(size_risk[i]-size_risk[j])
            net_pairs = deaths[i]*survivors[j]-deaths[j]*survivors[i]
            delta = .5*(donor-structural)*net_pairs/(deaths.sum()*survivors.sum())
            terms.append(delta)
            cells.append((site,year,names[i],names[j],delta))
        assert np.isclose(sum(terms),reference.donor-reference.struct)
    cells = pd.DataFrame(cells,columns=['site','year','a','b','delta'])
    print(cells.groupby(['site','a','b']).delta.mean().groupby(['a','b']).mean())

    h = individuals.load().merge(auc.reset_index()[['site','year']],
                                 left_on=['Site','Year'],right_on=['site','year'])
    inputs = pd.read_csv(OUT/'tagged_inputs.csv')
    h['cut'] = h.Site.map(inputs.groupby('site').cut.first())
    small = h.dropna(subset=['Surv','logSize']).query('logSize <= cut').copy()
    small['stage'] = small.Class.eq('A').astype(int)*2
    small = small.merge(inputs.dropna(subset=['donor'])[['site','stage']], on=['site','stage'],validate='m:1')
    small['death'] = 1-small.Surv
    matched = small.groupby(['Site','Year','logSize','Class']).death.agg(['sum','size']).unstack().dropna()
    n,d = matched['size'],matched['sum']
    weights = n.A*n.J/(n.A+n.J)
    numer = weights*(d.J/n.J-d.A/n.A)
    site_sums = pd.DataFrame({'numer':numer,'weight':weights}).groupby(level='Site').sum().to_numpy()
    rng = np.random.default_rng(413)
    draws = site_sums[rng.integers(len(site_sums),size=(12000,len(site_sums)))].sum(axis=1)
    print('Exact matches: strata, sites, stage counts, risk difference (J minus A), descriptive site bootstrap')
    print(len(matched),len(site_sums),n.sum().to_dict(),numer.sum()/weights.sum(),
          np.quantile(draws[:,0]/draws[:,1],[.025,.975]))


def pine():
    s = pd.read_csv(OUT/'tree_sign.csv')
    both = s.certificate.isin(['up','down']) & s.observed.isin(['up','down'])
    errors = s[(s.species==122)&(s.model=='struct')&both&(s.certificate!=s.observed)]
    a = pd.read_csv(OUT.parent/'multi-age/panel.csv.gz')
    age = a.age+a.year1-a.year
    a = a.assign(older=age>=150, stage=crown_state(a.CRb,a.MIST_CL_CDb))
    a = a[(a.SPCD==122)&((age<50)|(age>=150))&a['first'].isin(['intact','break'])
          &a.CR.between(0,100)&a.MIST_CL_CD.between(0,6)&a.CRb.between(0,100)&a.MIST_CL_CDb.between(0,6)]
    for r in errors.itertuples():
        g = a[(a.site==r.site)&np.isclose(a.year1,r.year)&np.isclose(a.year2,r.end)]
        counts = g.groupby('older').size()
        assert tuple(counts)==(r.young,r.older)
        crown = g.stage%3
        shared = set(crown[g.older]) & set(crown[~g.older])
        print(r.site,'young, older',tuple(counts),'shared crown bins',sorted(shared))


if __name__=='__main__':
    monkeyflower()
    pine()
