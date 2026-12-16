"""Paired mass changes from a separate published ITP birth cohort, no use of death times."""
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
raw=OUT.parents[1]/'work/three-wave-reserve/bw_RichM.txt'


def main():
    file=OUT/'growth-input.csv.gz'
    if not file.exists():
        a=pd.read_csv(raw,sep='\t')
        w=a.query("Sex=='F' and Rx=='Cont_Y3' and Cohort=='C2006'").copy()
        assert w.UMN.is_unique
        w.to_csv(file,index=False)
    w=pd.read_csv(file,na_values=['na'])
    cols=['W42d','W90d','W120d','W6mo','W12mo','W18mo','W24mo']
    ages=[42,90,120,183,365,548,730]
    rows=[]
    for site,g in w.groupby('Site'):
        for i,j in [(0,1),(1,3),(3,4),(4,5),(5,6)]:
            x=g[[cols[i],cols[j]]].dropna()
            assert (x>0).all().all()
            if x.empty:continue
            gain=np.log(x.iloc[:,1]/x.iloc[:,0])
            rows.append(dict(site=site,start=ages[i],end=ages[j],n=len(x),
                       geom_pct=100*np.expm1(gain.mean()),
                       median_pct=100*np.expm1(gain.median()),
                       median_pct_30days=100*np.expm1(gain.median()*30/(ages[j]-ages[i]))))
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'itp-growth.csv',index=False)
    print(result.query('start==183').round(3).to_string(index=False))


if __name__=='__main__':main()
