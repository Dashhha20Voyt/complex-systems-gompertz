"""Coverage screen for a prospective temperature landmark, with recovery recorded."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent


def main():
    path=OUT/'temperatures.csv.gz'
    if path.exists():
        all_data=pd.read_csv(path,parse_dates=['date_expe','DOD'])
    else:
        rows=[]
        for line in ['AKRJ','C57']:
            file=OUT.parents[1]/'work/weight-aging'/(line+'_F_data.csv')
            f=pd.read_csv(file,usecols=['mice','date_expe','BT','DOD'],parse_dates=['date_expe','DOD'])
            rows.append(f.assign(line=line))
        all_data=pd.concat(rows)
        all_data.to_csv(path,index=False)
    records=[]
    for (line,individual),f in all_data.groupby(['line','mice']):
        assert f.DOD.nunique()==1
        end=f.DOD.iloc[0]
        a=f.loc[f.date_expe<end].groupby('date_expe').BT.mean().dropna().sort_index()
        for delta in [1.,1.5,2.]:
            enough=len(a)>=4
            threshold=a.iloc[:2].median()-delta
            low=a.iloc[2:]<=threshold
            hits=low & low.shift(1,fill_value=False)
            yes=bool(hits.any())
            date=hits[hits].index[0] if yes else pd.NaT
            future=a[a.index>date] if yes else a.iloc[:0]
            records.append(dict(line=line,animal=individual,delta=delta,visits=len(a),
                enough=enough,hit=yes,later_visits=len(future),recovery=(future>threshold).any(),
                lead=(end-date).days if yes else np.nan,
                typical_gap=a.index.to_series().diff().dt.days.median() if len(a)>1 else np.nan))
    df=pd.DataFrame(records)
    df.to_csv(OUT/'mouse-individuals.csv',index=False)
    df['followed']=df.later_visits>0
    df.groupby(['line','delta']).agg(n=('animal','size'),at_least_4=('enough','sum'),hit=('hit','sum'),
        evaluable_recovery=('followed','sum'),recovered=('recovery','sum'),median_lead=('lead','median'),
        median_sampling_gap=('typical_gap','median')).to_csv(OUT/'mouse-coverage.csv')


if __name__=='__main__':main()
