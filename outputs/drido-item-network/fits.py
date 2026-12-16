"""Fit networks from observed deficit transitions without access to deaths."""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from network import OUT, pairs, estimate, validation_loss


def one_diet(diet):
    frame, items = pairs()
    frame = frame[frame.Diet==diet]
    cohorts = sorted(frame.Cohort.unique())
    gens = sorted({c[:3] for c in cohorts})
    rows, matrices, counts = [], [], []
    for label, ridge, core, delete in (
        [("primary",10,False,""), ("weak",1,False,""), ("strong",50,False,""),
         ("core",10,True,"")] + [("jack",10,False,g) for g in gens]):
        available = frame[~frame.Cohort.str.startswith(delete)] if delete else frame
        folds = [c for c in cohorts if not delete or not c.startswith(delete)]
        for fold in (["all"] if label=="primary" else []) + folds:
            train = available[available.Cohort!=fold]
            model = estimate(train,items,ridge,core)
            nodes = model["nodes"]
            n = len(nodes)
            row = dict(diet=diet,label=label,deleted=delete,fold=fold,pairs=len(train),
                       mice=train.MouseID.nunique(),k=n,cap=model["cap"],edges=model["supported"],
                       rho=model["rho"],jac=model["jac"],nodes="|".join(nodes))
            if label=="primary":
                for j,target in enumerate(nodes):
                    for k,source in enumerate(nodes):
                        theta=model["theta"]
                        matrices.append((diet,fold,target,source,theta[k,j]/180,
                                         theta[-1,j]/180 if j==k else 0,
                                         model["matrix"][j,k]/180,theta[n,j]/180,theta[n+1,j]/180))
                if fold=="all":
                    for item in items:
                        x,y=train["x_"+item],train["y_"+item]
                        counts.append((diet,item,int(((x==0)&(y==1)).sum()),
                                       int(((x==1)&(y==0)).sum()),item in nodes))
                else:
                    test = available[available.Cohort==fold]
                    null = estimate(train,items,ridge,no_edges=True)
                    assert null["nodes"]==nodes
                    row["loss"],row["n_opportunities"]=validation_loss(model,test)
                    row["loss_null"],_=validation_loss(null,test)
            rows.append(row)
        pd.DataFrame(rows).to_csv(OUT/f"pred_{diet}.csv",index=False)
        print(diet,label,delete,flush=True)
    pd.DataFrame(matrices,columns=["diet","fold","target","source","B_day","D_day","BD_day","eta1_day","eta2_day"]).to_csv(OUT/f"matrix_{diet}.csv.gz",index=False)
    pd.DataFrame(counts,columns=["diet","item","appearances","recoveries","included_full"]).to_csv(OUT/f"nodes_{diet}.csv",index=False)


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(one_diet, [d for d in ("AL","1D","2D","20","40") if not (OUT/f"nodes_{d}.csv").exists()]))
