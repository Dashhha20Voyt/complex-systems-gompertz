"""Out-of-period validation of orders derived from survivors, as specified in protocol.txt."""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / 'stage-risk-transfer'))
from transfer import individuals, matrices, OLD

EPS = 1e-10


def total(x):
    """Signed pairwise risk comparison. Zero also marks an unrankable pair."""
    x = np.asarray(x, dtype=float)
    diff = x[:, None] - x
    return (diff > EPS).astype(int) - (diff < -EPS).astype(int)


def pareto(a, b, eq_a, eq_b):
    win = ((a > 0) | eq_a) & ((b > 0) | eq_b) & ((a > 0) | (b > 0))
    return win.astype(int) - win.T.astype(int)


def equal_known(x):
    x = np.asarray(x, float)
    return abs(x[:, None] - x) <= EPS


@lru_cache(maxsize=512)
def upper_sets(n, key, eq_key):
    rel = np.frombuffer(key, dtype=np.int8).reshape(n,n)
    eq = np.frombuffer(eq_key, dtype=np.int8).reshape(n,n)
    masks = ((np.arange(2**n)[:,None] >> np.arange(n)) & 1)
    i,j = np.where((rel>0) | (eq>0))
    return masks[(masks[:,i] >= masks[:,j]).all(axis=1)]


def bounds(v, rel, eq=None):
    if eq is None:
        eq = np.eye(len(v))
    assert abs(sum(v)) < EPS
    m = upper_sets(len(v), rel.astype('int8').tobytes(), eq.astype('int8').tobytes())
    vals = m @ v
    return vals.min(), vals.max()


def certificate(v, rel):
    lo, hi = bounds(v, rel)
    if hi <= EPS and lo >= -EPS:
        return 'zero'
    if lo >= -EPS:
        return 'up'
    if hi <= EPS:
        return 'down'
    return 'both'


def evaluate(cases, survivors, rel):
    cases = np.asarray(cases)
    survivors = np.asarray(survivors)
    mass = cases[:,None] * survivors
    if mass.sum() == 0:
        return {}
    obs = np.divide(cases, cases+survivors, out=np.full(cases.shape,np.nan), where=cases+survivors>0)
    incl = np.triu((cases+survivors>0)[:,None] & (cases+survivors>0), k=1)
    a,b = rel[incl],total(obs)[incl]
    denominator = np.sqrt((a!=0).sum() * (b!=0).sum())
    return dict(auc=.5+.5*(mass*rel).sum()/mass.sum(),
                resolved=(mass*abs(rel)).sum()/mass.sum(),
                tau=a@b/denominator if denominator else np.nan,
                stages=int((cases+survivors>0).sum()))


def assess_sign(counts, deaths, lost, orders, meta, rows):
    if counts.min() < 0 or counts.sum(axis=1).min()==0:
        return
    n = counts.sum(axis=1)
    v = counts[1]/n[1] - counts[0]/n[0]
    lo = deaths[1]/n[1] - (deaths[0]+lost[0])/n[0]
    hi = (deaths[1]+lost[1])/n[1] - deaths[0]/n[0]
    determined = 'up' if lo>EPS else 'down' if hi< -EPS else 'zero' if max(abs(lo),abs(hi))<EPS else 'unknown'
    for model,rel in orders.items():
        direction='zero' if model=='flat' else certificate(v,rel)
        rows.append(dict(**meta,model=model,certificate=direction,observed=determined,
                         low=lo,high=hi,young=n[0],older=n[1],lost=sum(lost)))


def stats_for_groups(scorefile):
    data=pd.read_csv(scorefile)
    cols=['auc','tau','resolved']
    summaries=[]
    for (sample,weight),g in data.groupby(['sample','weight']):
        bysite=g.groupby(['unit','site','model'])[cols].mean().reset_index()
        table=bysite.pivot(index=['unit','site'],columns='model',values='auc')
        # Cluster all years of each site / all sites of each matrix study.
        vals=table.sub(table['struct'],axis=0)
        sums=vals.groupby(level='unit').sum()
        ns=vals.groupby(level='unit').size().to_numpy()
        rng=np.random.default_rng(74623)
        idx=rng.integers(len(ns),size=(12000,len(ns)))
        bs=sums.to_numpy()[idx].sum(axis=1)/ns[idx].sum(axis=1)[:,None]
        for i,k in enumerate(vals.columns):
            low,high=np.quantile(bs[:,i],[.025,.975])
            row=bysite[bysite.model==k][cols].mean().to_dict()
            summaries.append(dict(sample=sample,weight=weight,model=k,sites=len(table),clusters=len(ns),
                                  intervals=len(g[g.model==k]),delta=vals[k].mean(),low=low,high=high,**row))
    return pd.DataFrame(summaries)


def monkeyflower():
    data=individuals.load()
    known=data.dropna(subset=['Surv','logSize'])
    old_dir=OUT.parent/'stage-risk-transfer'
    target=pd.read_csv(old_dir/'conditional_score.csv').set_index(['site','year'])
    age=[]
    # Keep a continuous prefix only. Survival after the current year is not a feature.
    for (site,plant),g in data.groupby(['Site','id']):
        g=g.sort_values('Year')
        if g.Class.iloc[0]!='J':
            continue
        gaps=np.flatnonzero(np.diff(g.Year)!=1)
        if len(gaps):
            g=g.iloc[:gaps[0]+1]
        flowers=g[g.Class=='A']
        if len(flowers):
            age.extend((site,plant,y,int(y>flowers.Year.iloc[0])) for y in flowers.Year)
    age=pd.DataFrame(age,columns=['Site','id','Year','older'])
    rows=[]; signs=[]; levels=[]
    for site,sub in data.groupby('Site'):
        donors=known[(known.Region==sub.Region.iloc[0]) & (known.Site!=site) & (known.Year<=2011)]
        cut=donors.loc[donors.Class=='A','logSize'].median()
        if not np.isfinite(cut):
            continue
        early=sub[sub.Year<=2011]
        dest=early[(early.Surv==1) & early.logSizeNext.notna()]
        src=individuals.codes(dest,cut,True)
        mean=lambda v: v.groupby(src).mean().reindex(range(4)).to_numpy()
        dyn=mean((dest.logSizeNext<=cut).astype(float))
        projected=-mean(dest.logSizeNext)
        d=(1-donors.Surv).groupby(individuals.codes(donors,cut,True)).mean().reindex(range(4)).to_numpy()
        size=np.array([1.,0.,1.,0.])
        rs,rd=total(size),total(dyn)
        orders=dict(struct=rs,dynamic=rd,projection=rd,pareto=pareto(rs,rd,equal_known(size),equal_known(dyn)),
                    donor=total(d),continuous_projection=total(projected),flat=total(np.zeros(4)))
        for j in range(4):
            levels.append(dict(site=site,stage=j,cut=cut,dynamic=dyn[j],next_logsize=-projected[j],
                               donor=d[j],early_survivors=int((src==j).sum())))
        for yr,g in sub[sub.Year>=2012].groupby('Year'):
            g=g.assign(stage=individuals.codes(g,cut,True)).dropna(subset=['stage'])
            # Same stage support as the earlier 49-cell benchmark.
            supported=g[g.stage.isin(np.flatnonzero(np.isfinite(d)))].copy()
            meta=dict(site=site,unit=site,year=yr)
            complete = supported.stage.isin(np.flatnonzero(np.isfinite(dyn)))
            heldout=[('tagged',supported),('tagged_new_ids',supported[~supported.id.isin(early.id)]),
                     ('tagged_measured_states',supported[complete])]
            for sample,h in heldout if (site,yr) in target.index else []:
                obs=h.dropna(subset=['Surv'])
                dead=(1-obs.Surv).groupby(obs.stage).sum().reindex(range(4),fill_value=0).to_numpy()
                live=obs.Surv.groupby(obs.stage).sum().reindex(range(4),fill_value=0).to_numpy()
                if sample=='tagged':
                    assert len(obs)==target.loc[(site,yr),'n']
                for k,rel in orders.items():
                    score=evaluate(dead,live,rel)
                    if score:
                        rows.append(dict(**meta,model=k,sample=sample,weight='observed',records=len(obs),**score))
            a=g.merge(age,on=['Site','id','Year'],validate='1:1')
            counts=np.array([np.bincount(a[a.older==s].stage.astype(int),minlength=4) for s in [0,1]])
            deaths=np.array([(a.loc[a.older==s,'Surv']==0).sum() for s in [0,1]])
            lost=np.array([a.loc[a.older==s,'Surv'].isna().sum() for s in [0,1]])
            assess_sign(counts,deaths,lost,orders,dict(**meta,sample='flowering'),signs)
    pd.DataFrame(levels).to_csv(OUT/'tagged_inputs.csv',index=False)
    return rows, signs


# Chains of physical sizes in terms of author stage subscripts. Gaps are deliberately
# left unordered. A tuple represents equality on the recorded size dimension.
def stage_spec(species):
    if species.startswith('Asplenium'):
        return [[0,1,2,3]], [0]
    if species.startswith('Linum'):
        return [[0,1],[0,2]], [0]
    if species.startswith('Mimulus'):
        return [[1,2]], [1]
    return {
        'Astragalus scaphoides':([[1,2]],[1]),
        'Geum rivale':([[0,1,2,3]],[0]),
        'Orchis purpurea':([[2,3,4]],[2]),
        'Trillium grandiflorum':([[1,2,(3,5)]],[1]),
        'Trollius europaeus':([[0,1,2],[0,3,4,5]],[0]),
    }[species]


def matrix_orders(src,donors,low):
    n=len(donors)
    structural=np.zeros((n,n),int)
    eq=np.eye(n,dtype=bool)
    chains,_=stage_spec(src['species'])
    for chain in chains:
        prev=[]
        for item in chain:
            cur=list(item) if isinstance(item,tuple) else [item]
            eq[np.ix_(cur,cur)]=True
            structural[np.ix_(prev,cur)]=1
            structural[np.ix_(cur,prev)]=-1
            prev+=cur
    p=src['p']
    d=p[low,:].sum(axis=0)
    dyn=total(d)
    projection=np.zeros_like(dyn)
    for i in range(n):
        for j in range(i):
            v=p[:,i]-p[:,j]
            if np.isfinite(v).all():
                lo,hi=bounds(v,structural,eq)
                val=int(lo>=-EPS and hi>EPS)-int(hi<=EPS and lo< -EPS)
                projection[i,j],projection[j,i]=val,-val
    return dict(struct=structural,dynamic=dyn,projection=projection,donor=total(donors),
                pareto=pareto(structural,dyn,eq,equal_known(d)),flat=np.zeros_like(dyn)),d


def matrix_checks():
    db={r['id']:r for r in matrices.load('plant')}
    rows=[]; geum=[]; geum_inputs=[]; support=[]
    for r in pd.read_csv(OLD/'matrix_sites.csv').itertuples():
        src=db[r.start_id]
        donor=np.mean([db[int(i)]['d'] for i in str(r.donor_ids).split('|')],axis=0)
        first,second=[db[int(i)] for i in r.test_ids.split('|')]
        w=src['reproductive'].astype(float);w/=sum(w)
        active=(w>0)|np.any(src['u'][:,w>0]>0,axis=1)
        mass=src['u'][:,w>0]@w[w>0];start=mass/mass.sum()
        _,low=stage_spec(r.species)
        orders,_=matrix_orders(src,donor,low)
        for fut in [first,second]:
            mask=active & np.isfinite(fut['d']) & np.isfinite(donor)
            for weight,dist in [('uniform_active',np.ones(len(w))),('early_survivors',start)]:
                x=np.where(mask,dist,0.)
                if x.sum()==0:
                    support.append(dict(species=r.species,site=r.site,year=fut['year'],weight=weight,
                                        eligible_stages=0,status='no mass on supported stages'))
                    continue
                x=x/x.sum()
                q=np.clip(np.nan_to_num(fut['d']),0.,1.)
                q[q<EPS]=0.; q[q>1-EPS]=1.
                pairs=(x*q).sum()*(x*(1-q)).sum()
                support.append(dict(species=r.species,site=r.site,year=fut['year'],weight=weight,
                                    eligible_stages=int((x>0).sum()),status='scored' if pairs>0 else 'no death-survivor pair'))
                for k,rel in orders.items():
                    score=evaluate(x*q,x*(1-q),rel)
                    if score:
                        rows.append(dict(site=r.species+' / '+r.site,unit=r.study,year=fut['year'],sample='matrices',
                                         weight=weight,model=k,**score))
        if r.species=='Geum rivale':
            mass=first['u'][:,w>0]@w[w>0];mix=mass/mass.sum()
            for label,idx in [('seedling',low),('small_vegetative_or_lower',[0,1,2])]:
                variants,d=matrix_orders(src,donor,idx)
                for j,name in enumerate(src['stages']):
                    geum_inputs.append(dict(site=r.site,threshold=label,stage=name,dynamic=d[j],future_risk=second['d'][j],
                                          initial=w[j],future_mix=mix[j]))
                for k,rel in variants.items():
                    direction='zero' if k=='flat' else certificate(mix-w,rel)
                    geum.append(dict(site=r.site,threshold=label,model=k,certificate=direction,
                                     observed_composition=r.stage_component,total=r.observed))
    pd.DataFrame(geum).to_csv(OUT/'geum_certificates.csv',index=False)
    pd.DataFrame(geum_inputs).to_csv(OUT/'geum_inputs.csv',index=False)
    pd.DataFrame(support).to_csv(OUT/'matrix_support.csv',index=False)
    return rows


if __name__=='__main__':
    rows,signs=monkeyflower()
    rows+=matrix_checks()
    pd.DataFrame(rows).to_csv(OUT/'rank_scores.csv',index=False)
    stats_for_groups(OUT/'rank_scores.csv').to_csv(OUT/'rank_summary.csv',index=False)
    pd.DataFrame(signs).to_csv(OUT/'flowering_sign.csv',index=False)
