from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"age-vulnerability"))
import hazard


def save(name,data):
    pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False,float_format="%.10g")


def jack(main,reps):
    k=len(reps)
    se=pd.concat(reps,axis=1).std(axis=1,skipna=False)*(k-1)/np.sqrt(k)
    radius=student.ppf(.975,k-1)*se
    return pd.concat([main.rename("estimate"),(main-radius).rename("lo"),(main+radius).rename("hi")],axis=1)


def clustered(d,infl):
    scores=pd.DataFrame(infl).groupby([d.stratum,d.cluster],sort=True).sum()
    sizes=scores.groupby(level=0).transform("size").to_numpy(float)
    assert min(sizes)>=2
    centered=(scores-scores.groupby(level=0).transform("mean")).to_numpy()
    return centered*np.sqrt(sizes/(sizes-1))[:,None],len(scores)-d.stratum.nunique()
