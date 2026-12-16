"""Invert one simultaneous interval per centre to bound K for any fixed origin."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as student
from scipy.stats import invgauss

OUT=Path(__file__).resolve().parent
OLD=OUT.parent/'phase-ceilings'
sys.path.insert(0,str(OLD))
from sensitivity import estimates


def main():
    file=OLD/'itp.csv.gz' if OLD.exists() else OUT/'itp.csv.gz'
    f=pd.read_csv(file).query("sex=='f'")
    rows=[]
    for site,g in f.groupby('site'):
        x,y=estimates(g,450,180)
        lr=np.log(y/x)
        df=len(lr)-2
        se=lr[1:].std(ddof=1)*df/np.sqrt(df+1)
        lo,hi=np.exp(lr[0] + np.array([-1,1])*student.ppf(1-.025/3,df)*se)
        for t0 in [0,60,180,450]:
            a,b,c=[float(t-t0) for t in (630,810,990)]
            limits=np.array([(c**k-b**k)/(b**k-a**k) for k in range(1,13)])
            rows.append(dict(site=site,origin=t0,ratio=np.exp(lr[0]),lo=lo,hi=hi,
                min_point=int(np.flatnonzero(limits>=np.exp(lr[0]))[0])+1,
                min_conf=int(np.flatnonzero(limits>=lo)[0])+1,
                cap4=limits[3],cap5=limits[4]))
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    pd.DataFrame(rows).to_csv(OUT/'itp-limits.csv',index=False)
    rows=[]
    for pe in (1,8):
        for mean in (3,12,30,90):
            law=invgauss(1/pe,scale=mean*pe)
            mid,last=-np.diff(law.logsf([10,15,20]))/5
            assert np.isclose(law.mean()**2/law.var(),pe)
            rows.append(dict(Pe=pe,mean=mean,ratio=last/mid))
    pd.DataFrame(rows).to_csv(OUT/'diffusion-counterexample.csv',index=False)


if __name__=='__main__':main()
