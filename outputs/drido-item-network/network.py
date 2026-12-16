"""Fit the physiology-only endpoint model. No mortality file is read here."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent
WAVES = ("Y1B", "Y2A", "Y2B")
OMIT = {"AgeInDays", "BWTest", "Frailty", "FrailtyAdj", "Temperature", "TDA"}
CORE = {"Alopecia", "CoatCondition", "GaitDisorders", "Kyphosis", "TailStiffening",
        "Tremor", "VisionLoss", "VestibDisturbance"}


def pairs():
    df = pd.read_csv(OUT/"items.csv.gz")
    items = sorted(c.split("_Frailty_")[1] for c in df if c.startswith("Y1B_Frailty_")
                   and c.split("_Frailty_")[1] not in OMIT)
    assert len(items) == 22 and df.MouseID.is_unique
    records = []
    for w, (first, last) in enumerate(zip(WAVES, WAVES[1:])):
        a = df[[first+"_Frailty_"+k for k in items]].to_numpy(float)
        b = df[[last+"_Frailty_"+k for k in items]].to_numpy(float)
        age0, age1 = [df[v+"_Frailty_AgeInDays"].to_numpy(float) for v in (first,last)]
        valid = np.isfinite(a).all(1) & np.isfinite(b).all(1) & np.isfinite(age0+age1)
        assert np.isin(a[valid], [0., .5, 1.]).all() and np.isin(b[valid], [0., .5, 1.]).all()
        assert (age0[valid]>180).all() and (age1[valid]<673).all() and (age1[valid]>age0[valid]).all()
        part = df.loc[valid, ["MouseID","Diet","Cohort"]].copy()
        part["wave"] = w
        part["dt"] = (age1[valid]-age0[valid])/180
        for i,k in enumerate(items):
            part["x_"+k] = (a[valid,i]>0).astype(float)
            part["y_"+k] = (b[valid,i]>0).astype(float)
        records.append(part)
    return pd.concat(records, ignore_index=True), items


def arrays(frame, nodes):
    x, y = [np.ascontiguousarray(frame[[p+k for k in nodes]].to_numpy()) for p in ("x_","y_")]
    return x, y, frame.wave.to_numpy(int), frame.dt.to_numpy(float)[:,None]


def transition(x, w, dt, theta):
    k = x.shape[1]
    q = theta[k:k+2][w] + x @ theta[:k]  # internal orientation source by target
    d = theta[-1]
    z = q+d
    survival = np.exp(-dt*z)
    fraction = q/z
    change = -np.expm1(-dt*z)
    prob = fraction*change + x*survival
    dq = d/z**2*change + (fraction-x)*dt*survival
    dd = -q/z**2*change + (fraction-x)*dt*survival
    return prob, dq, dd


def loss(params, x, y, w, dt, ridge):
    k = x.shape[1]
    theta = params.reshape(k+3, k)
    prob, dq, dd = transition(x, w, dt, theta)
    prob = np.clip(prob, 1e-14, 1-1e-14)
    nll = -np.sum(np.where(y==1, np.log(prob), np.log1p(-prob)))
    g = (prob-y)/(prob*(1-prob))
    v = g*dq
    gradient = np.vstack([x.T@v + ridge*theta[:k], v[w==0].sum(0), v[w==1].sum(0), (g*dd).sum(0)])
    return nll+.5*ridge*np.sum(theta[:k]**2), gradient.ravel()


def estimate(frame, items, ridge=10, core=False, no_edges=False):
    x, y, _, _ = arrays(frame, items)
    gain = ((x==0)&(y==1)).sum(0)
    repair = ((x==1)&(y==0)).sum(0)
    nodes = [k for k,n,m in zip(items,gain,repair) if (k in CORE if core else min(n,m)>=5)]
    x,y,w,dt = arrays(frame, nodes)
    k = len(nodes)
    theta = np.zeros((k+3,k))
    theta[k:k+2] = .15
    theta[-1] = .45
    bounds = [(0, 0) if no_edges or i==j else (0,10) for i in range(k) for j in range(k)]
    bounds += [(1e-6,15)]*(3*k)
    fit = minimize(loss, theta.ravel(), args=(x,y,w,dt,ridge), jac=True, method="L-BFGS-B",
                   bounds=bounds, options=dict(maxiter=1200, ftol=2e-10, gtol=1e-5, maxls=50))
    theta = fit.x.reshape(k+3,k)
    if not fit.success:
        # The likelihood factorizes exactly by target; solve the smaller problems
        # from the joint iterate if disparate rates stall the joint optimiser.
        for j in range(k):
            def column_loss(v):
                q=v[k:k+2][w]+x@v[:k]
                d=v[-1]
                z=q+d
                dur=dt[:,0]
                surv=np.exp(-dur*z)
                change=-np.expm1(-dur*z)
                frac=q/z
                p=np.clip(frac*change+x[:,j]*surv,1e-14,1-1e-14)
                g=(p-y[:,j])/(p*(1-p))
                common=(frac-x[:,j])*dur*surv
                vq=g*(d/z**2*change+common)
                gd=g*(-q/z**2*change+common)
                val=-np.where(y[:,j]==1,np.log(p),np.log1p(-p)).sum()+.5*ridge*(v[:k]@v[:k])
                grad=np.r_[x.T@vq+ridge*v[:k],vq[w==0].sum(),vq[w==1].sum(),gd.sum()]
                return val,grad
            small=minimize(column_loss,theta[:,j],bounds=bounds[j::k],jac=True,method="L-BFGS-B",
                           options=dict(maxiter=3000,maxls=75,ftol=1e-12))
            if not small.success:
                raise RuntimeError((nodes[j],small.message))
            theta[:,j]=small.x
    matrix = theta[:k].T-np.diag(theta[-1])
    rho = np.linalg.eigvals(matrix).real.max()/180
    jac = np.linalg.eigvals(matrix-np.diag(theta[k:k+2].mean(0))).real.max()/180
    return dict(nodes=nodes, theta=theta, matrix=matrix, rho=rho, jac=jac,
                cap=int((theta[k:]>=14.99).sum()), supported=int((theta[:k]>1e-6).sum()))


def validation_loss(model, frame):
    x,y,w,dt = arrays(frame, model["nodes"])
    p = np.clip(transition(x,w,dt,model["theta"])[0], 1e-12, 1-1e-12)
    return -np.where(y==1,np.log(p),np.log1p(-p)).sum(), int(y.size)
