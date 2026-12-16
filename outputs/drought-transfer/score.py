"""Verify frozen file, score within site-year and average sites. python score.py CACHE OUT"""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from forecast import first_exit


def balance(g,cols):
    return g.groupby(['site','year'])[cols].mean().groupby('site').mean()


def weighted_scores(group,minimum=1):
    predicted=group[group.base3.notna() & group.source_sites.ge(minimum)].copy()
    known=predicted.dropna(subset=['outcome3']).copy()
    rec=dict(eligible=len(group),eligible_sites=group.site.nunique(),forecast=len(predicted),
             known=len(known),missing=len(predicted)-len(known),sites=known.site.nunique(),
             cells=known.cell.nunique(),events=len(known[['site','year']].drop_duplicates()),
             trees=len(known[['site','tree']].drop_duplicates()),failures=int(known.outcome3.sum()))
    if known.empty:
        return rec
    names=['err_base3','err_tail3','gain3','err_freq3','outcome3','base3','tail3','freq3']
    sites=balance(known,names)
    m=sites.mean()
    rec.update(m.to_dict(),pooled_gain=known.gain3.mean(),positive_sites=int(sites.gain3.gt(0).sum()))
    ones=predicted.dropna(subset=['outcome1'])
    rec['gain1']=balance(ones,['gain1']).gain1.mean()
    rec['gain_without_one_site_min']=(sites.gain3.sum()-sites.gain3.max())/(len(sites)-1) if len(sites)>1 else np.nan
    rec['gain_without_one_site_max']=(sites.gain3.sum()-sites.gain3.min())/(len(sites)-1) if len(sites)>1 else np.nan
    for label,fn in [('lower',np.minimum),('upper',np.maximum)]:
        at_zero=predicted.base3**2-predicted.tail3**2
        at_one=(1-predicted.base3)**2-(1-predicted.tail3)**2
        predicted[label]=predicted.gain3.fillna(fn(at_zero,at_one))
        rec['missing_'+label]=balance(predicted,[label])[label].mean()
    unit=known[['site','cell']].drop_duplicates().set_index('site').cell
    block=sites.gain3.groupby(unit).agg(['sum','count'])
    rec['gain_equal_cells']=block['sum'].div(block['count']).mean()
    if len(block)>1:
        # Re-sample target weather cells, retaining all sites sharing each cell.
        # Descriptive uncertainty conditional on frozen training sample.
        draw=np.random.default_rng(20261211).integers(len(block),size=(12000,len(block)))
        bootstrap=block['sum'].to_numpy()[draw].sum(axis=1)/block['count'].to_numpy()[draw].sum(axis=1)
        rec['boot_cell_low'],rec['boot_cell_high']=np.quantile(bootstrap,[.025,.975])
    return rec


def main(cache,out):
    frozen=json.loads((out/'freeze.json').read_text(encoding='utf-8'))
    assert frozen['sha256']==hashlib.sha256((out/'predictions.csv').read_bytes()).hexdigest()
    pred=pd.read_csv(out/'predictions.csv')
    labels=pd.read_csv(cache/'labels.csv')
    labels['outcome3']=[first_exit(v) for v in labels[['y1','y2','y3']].to_numpy()]
    labels['outcome1']=[first_exit([v]) for v in labels.y1]
    labels.to_csv(out/'observations.csv',index=False)
    df=pred.merge(labels,on='eid',validate='many_to_one')
    assert len(pred)==len(df) and len(labels)*2==len(df)
    for horizon in [1,3]:
        for model in (['base','tail','freq'] if horizon==3 else ['base','tail']):
            col=model+str(horizon)
            df['err_'+col]=(df[col]-df['outcome'+str(horizon)])**2
        df['gain'+str(horizon)]=df['err_base'+str(horizon)]-df['err_tail'+str(horizon)]
    totals=[];sub=[];regional=[]
    for (part,mode),g in df.groupby(['part','mode']):
        for minimum in [1,2]:
            totals.append(dict(part=part,mode=mode,minimum_source_sites=minimum,**weighted_scores(g,minimum)))
        for site,s in g.groupby('site'):
            sub.append(dict(part=part,mode=mode,site=site,country=s.country.iloc[0],**weighted_scores(s)))
        if part=='external':
            for country,c in g.groupby('country'):
                for condition,sel in [('only',c),('omit',g[g.country!=country])]:
                    regional.append(dict(country=country,condition=condition,mode=mode,**weighted_scores(sel)))
    scores=pd.DataFrame(totals)
    scores.to_csv(out/'scores.csv',index=False)
    pd.DataFrame(sub).to_csv(out/'site_scores.csv',index=False)
    pd.DataFrame(regional).to_csv(out/'country_scores.csv',index=False)
    print(scores[['part','mode','minimum_source_sites','eligible','forecast','known','sites','cells','err_base3',
                  'err_tail3','gain3','err_freq3','outcome3','base3','tail3','boot_cell_low','boot_cell_high']].round(5).to_string(index=False))


if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
