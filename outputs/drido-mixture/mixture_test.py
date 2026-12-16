"""Direct test of the mixture bound for log-survival, jointly over 12 cohorts."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/"drido-shape-transfer"))
from shape import rates


def main():
    local=OUT/"lifespan.csv"
    x=pd.read_csv(local if local.exists() else OUT.parents[1]/"work/drido-stop-test/lifespan.csv")
    x=x[x.SurvDays>450]
    clusters=sorted(x.Cohort.unique());k=len(clusters)
    weights=np.vstack([np.ones(k),1-np.eye(k),
        np.random.default_rng(411).multinomial(k,np.full(k,1/k),20000)])
    rows=[];generation=[]
    for diet,g in x.groupby("Diet"):
        vals=rates(g,clusters,weights)[:,0,:]
        c=vals[:,2]-5/3*vals[:,1]
        se=c[1:k+1].std(ddof=1)*(k-1)/np.sqrt(k)
        d=g.Died & g.COE.ne("Missing (MSG)")
        row=dict(diet=diet,n=len(g),first=vals[0,0],middle=vals[0,1],last=vals[0,2],
                 ceiling=5/3*vals[0,1],contrast=c[0],se=se,
                 p_one_sided=student.sf(c[0]/se,k-1))
        for a,b in [(450,630),(630,810),(810,990)]:
            row["d"+str(b)]=(d & (g.SurvDays>a)&(g.SurvDays<=b)).sum()
            row["c"+str(b)]=(~d & (g.SurvDays>a)&(g.SurvDays<=b)).sum()
        for label,cut in [("jack",.975),("bonf",1-.05/10)]:
            radius=student.ppf(cut,k-1)*se
            row[label+"_lo"],row[label+"_hi"]=c[0]-radius,c[0]+radius
        row["boot_lo"],row["boot_hi"]=np.quantile(c[1+k:],[.025,.975])
        rows.append(row)
        alt=g.assign(Cohort=g.Generation)
        gens=sorted(alt.Cohort.unique());ng=len(gens)
        v=rates(alt,gens,np.vstack([np.ones(ng),1-np.eye(ng)]))[:,0,:]
        gc=v[:,2]-5/3*v[:,1]
        err=gc[1:].std(ddof=1)*(ng-1)/np.sqrt(ng)
        generation.append(dict(diet=diet,contrast=gc[0],
                         lo=gc[0]-student.ppf(.975,ng-1)*err,hi=gc[0]+student.ppf(.975,ng-1)*err,
                         family_lo=gc[0]-student.ppf(.995,ng-1)*err,family_hi=gc[0]+student.ppf(.995,ng-1)*err))
    f=pd.DataFrame(rows)
    q=f.p_one_sided.sort_values()
    f["p_holm"]=np.minimum(1,(q*np.arange(len(q),0,-1)).cummax()).reindex(f.index)
    f.to_csv(OUT/"mixture.csv",index=False)
    pd.DataFrame(generation).to_csv(OUT/"generation_sensitivity.csv",index=False)
    print(f.round(4).to_string(index=False))


if __name__=="__main__":main()
