"""Build separate predictor and outcome files. Requires pandas/numpy/openpyxl."""
import io
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import load_workbook

def main(raw,cache,out):
    sites=pd.read_csv(out/'site_registry.csv').set_index('site')
    monthly=pd.read_csv(out/'monthly_spei3.csv',parse_dates=['month'])
    calendar=[]
    for site,g in monthly.groupby('site'):
        x=g.set_index('month').sort_index().spei3
        assert x.index.is_unique and len(x)==1488
        for year in range(1948,2020):
            june=pd.Timestamp(year,6,1)
            pre=x.loc[june-pd.DateOffset(months=12):june-pd.DateOffset(months=1)]
            current=x.loc[str(year)]
            j=x.loc[june]
            calendar.append(dict(site=site,year=year,june=j,ante=(-pre).clip(lower=0).mean(),
                                 year_average=current.mean(),months_dry=current.le(-1).sum(),
                                 event=bool(j<=-1 and x.loc[pd.Timestamp(year-1,6,1)]>-1)))
    c=pd.DataFrame(calendar)
    c.to_csv(out/'annual_climate.csv',index=False)
    source=pd.read_csv(raw/'events.csv',usecols=['SiteID','TreeID','Species']).drop_duplicates()
    source=source[source.Species.isin(['Tsuga dumosa','Pinus fenzeliana subsp. kwangtungensis'])]
    allowed=set(zip(source.SiteID,source.TreeID))
    book=load_workbook(raw/'tree1.xlsx',read_only=True,data_only=True)
    rows=iter(book['Tree_ring_width'].values)
    names,tree,core=[next(rows)[1:] for _ in range(3)]
    values=list(rows);book.close()
    years=np.array([int(r[0]) for r in values])
    assert np.all(np.diff(years)==1)
    su=np.array([[v if isinstance(v,(int,float)) else np.nan for v in r[1:]] for r in values])
    meta=pd.DataFrame({'site':names,'tree':tree,'core':core})
    trees=[]
    for (site,tree),g in meta.groupby(['site','tree']):
        if (site,tree) in allowed and g.core.is_unique:
            trees.append((site,tree,pd.DataFrame(su[:,g.index],index=years)))
    skips=[]
    for site,s in sites[sites.part=='external'].iterrows():
        if s.distance_su_km<50:continue
        lines=(cache/(site+'.txt')).read_text(encoding='utf-8-sig',errors='replace').splitlines()
        start=next(i for i,v in enumerate(lines) if v.startswith('age_CE\t'))
        a=pd.read_csv(io.StringIO('\n'.join(lines[start:])),sep='\t',index_col=0)
        assert a.index.is_unique and a.index.is_monotonic_increasing
        groups={}
        for col in a:
            m=re.fullmatch(r'(.+?\d)([a-zA-Z])_raw',col)
            if not m:
                skips.append({'site':site,'series':col})
                continue
            groups.setdefault(m[1].upper(),[]).append(col)
        for tree,cols in groups.items():
            panel=a[cols].apply(pd.to_numeric,errors='raise')
            assert panel.min().min()>=0 and panel.max().max()<300
            trees.append((site,tree,panel))
    pd.DataFrame(skips,columns=['site','series']).to_csv(out/'unassigned_cores.csv',index=False)
    lookup={s:list(g.itertuples()) for s,g in c[c.event&c.year.between(1950,2015)].groupby('site')}
    records=[]
    for site,tree,panel in trees:
        ids=panel.dropna(how='all').index
        if len(ids)==0:continue
        prev=-100; s=sites.loc[site]
        for yr in lookup.get(site,[]):
            y=yr.year
            if y-prev<=3 or y<ids[0] or y>ids[-1]:continue
            window=panel.reindex(range(y-4,y+4)).to_numpy()
            sel=np.isfinite(window[:5]).all(axis=0)
            if not sel.any():continue
            val=window[:,sel].mean(axis=1)
            if val[:4].mean()<=0:continue
            val=val/val[:4].mean()
            if not .5<val[4]<.9:continue
            prev=y
            records.append(dict(site=site,tree=tree,eid=f'{site}/{tree}/{y}',year=y,age=int(y-ids[0]+1),
                                part=s.part,country=s.country if s.part=='external' else 'China',
                                cell=f'{s.ix}/{s.iy}',env=s.env,local=s.local,june=yr.june,ante=yr.ante,
                                x=val[4],y1=val[5],y2=val[6],y3=val[7]))
    d=pd.DataFrame(records)
    assert d.eid.is_unique
    predictors=d.drop(columns=['y1','y2','y3'])
    predictors.to_csv(cache/'features.csv',index=False)
    d[d.part=='pine'].to_csv(cache/'pine.csv',index=False)
    d[['eid','y1','y2','y3']].to_csv(cache/'labels.csv',index=False)
    print(d.groupby('part').agg(records=('eid','size'),sites=('site','nunique')))
if __name__=='__main__':main(*map(Path,sys.argv[1:4]))
