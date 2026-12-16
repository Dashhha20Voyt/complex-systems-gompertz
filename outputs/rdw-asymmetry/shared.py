from pathlib import Path
import sys
OUT=Path(__file__).resolve().parent
OLD=OUT.parent/"marker-scaling"
sys.path.insert(0,str(OLD))
import risk
from data import np,pd,hazard,clustered
from scipy.stats import t as student


def save(name,data):
    pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False,float_format="%.10g")


def fit(d,X):
    w=d.wt.to_numpy()/d.wt.mean();y=d.event.to_numpy()
    b,inv,mean=hazard.poisson(X,w,y,d.duration.to_numpy())
    inf,df=clustered(d,(X*(w*(y-mean))[:,None])@inv)
    return b,inf,df


def avg(b,U,X):
    rates=np.exp(X@b)
    return rates.mean(),U@(rates@X/len(X))
