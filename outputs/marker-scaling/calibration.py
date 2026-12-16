from data import np,pd,save
from forecast import frame,early_fit,zdesign,scoring_weights
from common import jack


def calc(d):
    rows=[]
    for f in sorted(d.fold.unique()):
        young=d[(~d.old)&(d.fold!=f)]
        train=d[d.old&(d.fold!=f)&d.rd.between(13.5,14.5)]
        test=d[d.old&(d.fold==f)]
        beta=early_fit(young)
        early=np.exp(zdesign(train)@beta[:-1]);risk=np.exp(zdesign(test)@beta[:-1])
        bounds=np.linspace(0,1,4)
        dt=np.clip(train.dt.to_numpy()[:,None]-bounds[:-1],0,1/3)
        ev=np.array([train.loc[(train.dt>a)&(train.dt<=b+1.e-12),"y"].sum() for a,b in zip(bounds[:-1],bounds[1:])])
        assert ev.sum()==train.y.sum() and np.allclose(dt.sum(axis=1),train.dt)
        factors=ev/(early@dt);whole=train.y.sum()/(early@train.dt)
        for label,K in [("window_average",whole),("integrate_three_intervals",factors.mean()),("first_interval_only",factors[0])]:
            h=risk*(K+np.expm1(beta[-1]*test.r));assert (h>0).all()
            p=-np.expm1(-h);w=scoring_weights(test);y=test.y.to_numpy()
            rows.append(dict(fold=f,model=label,predicted=p.mean(),observed=w@y/len(y),
                brier=w@((p-y)**2)/len(y),logloss=w@np.where(y==1,-np.log(p),h)/len(y),K=K,
                k1=factors[0],k2=factors[1],k3=factors[2]))
    df=pd.DataFrame(rows)
    m=df.groupby("model").mean(numeric_only=True)
    m.loc["integrated_minus_original"]=m.loc["integrate_three_intervals"]-m.loc["window_average"]
    return m.stack().rename_axis(["model","metric"]),df

if __name__=="__main__":
    d=frame("mouse",150);v,t=calc(d);save("calibration_folds",t)
    save("calibration",jack(v,[calc(d[d.fold!=f])[0] for f in d.fold.unique()]).reset_index())
