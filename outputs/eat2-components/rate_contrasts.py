"""Rate differences and differences in differences over shared age × duration cells."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent


def main():
    f=pd.read_csv(OUT/'input.csv.gz')
    f=f[f.D>f.B]
    cells=[]; changes=[]; summary=[]
    for (batch,scanner,line),sub in f.groupby(['batch','scanner','line']):
        b=sub.B.to_numpy()
        d=sub.D.to_numpy()
        for width in [4,3]:
            for j in [0,1]:
                t=12+j*width
                for u in [0,2]:
                    begin=np.maximum(t,b+u)
                    end=np.minimum(np.minimum(t+width,b+u+2),d)
                    dur=np.maximum(0,end-begin).sum()
                    dies=((d>t)&(d<=t+width)&(d>b+u)&(d<=b+u+2)).sum()
                    cells.append(dict(batch=batch,scanner=scanner,line=line,width=width,
                        age_band=j,lag_band=u//2,exposure=dur,events=dies,
                        rate=dies/dur if dur else np.nan))
    raw=pd.DataFrame(cells)
    raw.to_csv(OUT/'rate-cells.csv',index=False)
    for (batch,scanner,width),sub in raw.groupby(['batch','scanner','width']):
        # All eight cells must be represented by at least 5 worm-days.
        if len(sub)!=8 or sub.exposure.min()<5:
            continue
        tab=sub.pivot(index=['age_band','lag_band'],columns='line',values='rate')
        gap=(tab.eat2-tab.WT).unstack()
        changes.append(dict(batch=batch,scanner=scanner,width=width,
              level=gap.to_numpy().mean(),age=(gap.loc[1]-gap.loc[0]).mean(),
              duration=(gap[1]-gap[0]).mean()))
    dat=pd.DataFrame(changes)
    dat.to_csv(OUT/'rate-contrasts-scanners.csv',index=False)
    for (batch,width),sub in dat.groupby(['batch','width']):
        for term in ['level','age','duration']:
            x=sub[term]
            margin=student.ppf(.975,len(x)-1)*x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else np.nan
            summary.append(dict(batch=batch,width=width,term=term,n=len(x),mean=x.mean(),
                         lo=x.mean()-margin,hi=x.mean()+margin))
    pd.DataFrame(summary).to_csv(OUT/'rate-contrast-summary.csv',index=False)


if __name__=='__main__':
    main()
