"""Time-to-both-movement-events vs an independently scored morphological marker."""
import hashlib
import numpy as np
import pandas as pd
from panels import ROOT, OUT
from analyze import shape
from evaluate import get_risks

AGES=[6,10,14,18]
def make_panel(g, name):
    rows=[]
    for band,age in enumerate(AGES,1):
        x=g[g[name]>age].copy()
        x['band']=band
        x['y']=(x[name]<=age+4).astype(float)
        rows.append(x)
    return pd.concat(rows,ignore_index=True)

def main():
    path=ROOT/'work/data28/all_spans.csv.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f'
    control=pd.read_csv(path).query('control==1')
    assert control.Censored.eq(0).all() and control.status.eq(1).all()
    g=control[control[['expansion','slow_age','movement_cessation']].gt(0).all(axis=1)].copy()
    g['id']=g.e_wrm
    g['unit']=g.Experiment+'|'+g['Plate.Name']
    g['cell']=g.Experiment+'/'+g.food+'/'+g.temperature.astype(str)
    g['both']=g[['slow_age','movement_cessation']].max(axis=1)
    # Deterministic alternation of hashed plates inside each experiment.
    plates=g[['Experiment','unit']].drop_duplicates().copy()
    plates['order']=plates.unit.map(lambda s:hashlib.sha256(('pair-age37/'+s).encode()).hexdigest())
    plates=plates.sort_values(['Experiment','order'])
    plates['a']=plates.groupby('Experiment').cumcount()%2==0
    g=g.merge(plates[['unit','a']],on='unit',validate='m:1')
    a,b=g[g.a],g[~g.a]
    assert set(a.id).isdisjoint(b.id) and set(a.unit).isdisjoint(b.unit)
    ap=make_panel(a,'both'); bp=make_panel(b,'expansion')
    margins=pd.concat([h.groupby(['cell','band']).size().rename(n) for h,n in [(ap,'a'),(bp,'b')]],axis=1).fillna(0)
    cap=margins.min(axis=1).unstack(fill_value=0).min(axis=1)
    cap=cap[cap>=2]
    rows=[];stats=[]
    for name,cells in [('all',cap)]+[(s,cap.loc[[s]]) for s in cap.index]:
        w=cells/cells.sum()
        x=a[a.cell.isin(w.index)]; v=b[b.cell.isin(w.index)]
        if min(h[h.cell.isin(w.index)].groupby('band').size().min() for h in [ap,bp])<25:
            continue
        curves={}
        for label, src, marker in [('joint',x,'both'),('vigorous',x,'slow_age'),('residual',x,'movement_cessation'),
                                   ('death',v,'expansion')]:
            series=make_panel(src,marker)
            # Some single markers can already be exhausted at the oldest age.
            counts=series.groupby(['cell','band']).size().unstack().reindex(index=w.index,columns=range(1,5))
            if counts.isna().any().any():
                curves[label]=np.full(4,np.nan);continue
            result,_=get_risks(series,w,4,2849)
            curves[label]=np.array([result['risk'+str(j)] for j in range(1,5)])
            if label in ['joint','death']:
                rows.append(dict(conditions=name,marker=label,point=shape(curves[label]),
                    confirmed=result['confirmed'],units=result['B_units'],n=result['B_subjects'],
                    **{k:result.get(k) for k in ['RR','RRlo','RRhi']}))
        def combined_prob(group,age):
            return (group.slow_age<=age).mean()*(group.movement_cessation<=age).mean()
        independent=np.zeros(4)
        for c,weight in w.items():
            group=x[x.cell.eq(c)]
            for j,t in enumerate(AGES):
                old=combined_prob(group,t)
                independent[j]+=weight*(combined_prob(group,t+4)-old)/(1-old)
        curves['independent']=independent
        paired=v.expansion-v.both
        stats.append(dict(conditions=name,controls_total=len(control),positive_markers=len(g),
            nA=len(x),nB=len(v),cells=len(w),joint_class=shape(curves['joint']),ind_class=shape(independent),
            residual_class=shape(curves['residual']),vigorous_class=shape(curves['vigorous']),death_class=shape(curves['death']),
            alive_after_one_day=int((paired>1).sum()),ordered_reversed=int((paired<0).sum()),
            tied=int((paired==0).sum()),lag_median=paired.median(),same_last=int(v.both.eq(v.movement_cessation).sum())))
        for j,t in enumerate(AGES):
            for label,vals in curves.items():
                rows.append(dict(conditions=name,marker=label,age=t,probability=vals[j]))
    pd.DataFrame(rows).to_csv(OUT/'timing_curves.csv',index=False)
    summary=pd.DataFrame(stats);summary.to_csv(OUT/'timing.csv',index=False)
    print(summary.to_string(index=False))

if __name__=='__main__':main()
