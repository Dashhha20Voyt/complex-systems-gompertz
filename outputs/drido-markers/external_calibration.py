"""Re-score the prior 120-day-peak model externally; no test-set recalibration of forecasts."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize
from scipy.special import expit, logit

from markers import OUT, features, fit, landmarks, save, source_tables, targets
from analyze import auc
from external import external_tables
from followup import add_rolling


def main():
    w,info=source_tables()
    dev=add_rolling(landmarks(w,info),w)
    held=[]
    for strain in ("AKRJ_F","C57_F"):
        w,info=external_tables(strain)
        p=add_rolling(landmarks(w,info),w)
        held.append(p[p.entry<=p.landmark-120])
    d=pd.concat([dev,*held],ignore_index=True)
    tr=np.arange(len(d))<len(dev)
    d["ratio"]=d["rolling"]
    X=features(d,tr,"dynamic")
    rows=[]
    for h in (30,60,180):
        y,weights=targets(dev,h)
        b=fit(X[tr],y,weights,.1)
        ext=d[~tr].assign(pred=expit(b[0]+X[~tr]@b[1:]))
        for strain,g in ext.groupby("Generation"):
            p=g.pred.to_numpy()
            y=g.days.le(h).to_numpy(dtype=float)
            lp=logit(p)
            row=dict(strain=strain,age=g.landmark.iloc[0],horizon=h,n=len(g),events=y.sum(),
                     auc=auc(y,np.ones(len(y)),p),observed=y.mean(),predicted=p.mean(),
                     observed_minus_predicted=(y-p).mean(),intercept_offset=np.nan,
                     calibration_slope=np.nan,slope_se=np.nan)
            if 0<y.sum()<len(y):
                row["intercept_offset"]=brentq(lambda a:(expit(a+lp)-y).sum(),-50,50)
                xx=np.column_stack([np.ones(len(y)),lp-lp.mean()])
                def objective(coef):
                    z=xx@coef
                    return np.sum(np.logaddexp(0.,z)-y*z), xx.T@(expit(z)-y)
                opt=minimize(objective,[0.,1.],jac=True,method="BFGS")
                assert opt.success
                pr=expit(xx@opt.x)
                cov=np.linalg.inv(xx.T@((pr*(1-pr))[:,None]*xx))
                row.update(calibration_slope=opt.x[1],slope_se=np.sqrt(cov[1,1]))
            rows.append(row)
    table=pd.DataFrame(rows)
    old=pd.read_csv(OUT.parent/"weight-aging/followup_external120.csv")
    check=table.merge(old,on=["strain","horizon"],validate="one_to_one")
    np.testing.assert_allclose(check.predicted_x,check.predicted_y,atol=1.e-9)
    save("external_weight_calibration",table)


if __name__=="__main__":
    main()
