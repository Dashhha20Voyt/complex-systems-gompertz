"""Exploratory held-age test of the composition formula for the fixed RDW contrast."""
from scipy.optimize import minimize
from data import np,pd,OUT,save
from common import jack,hazard


def frame(spec):
    p=pd.read_csv(OUT/(spec+"_panel.csv"))
    if spec=="mouse":
        d=pd.DataFrame(dict(age=p.entry,fold=p.fold,r=p.RDW,loss=p.weight,aux=p.rate,group=p.Diet,wt=1.,
             dt=np.minimum(p.days,150)/150,y=(p.event&(p.days<=150)).astype(float)))
        return d,[450,600,750,900],1000/150
    p=p[p.entry.between(50,79)].copy()
    age=p.entry//10*10
    d=pd.DataFrame(dict(age=age,fold=p.fold,r=p.RDW,loss=p.weight,aux=(p.entry-age-4.5)/5,group=p.sex,wt=p.wt,
        dt=np.minimum(p.months+.5,60)/60,y=(p.died.eq(1)&p.months.lt(60)).astype(float)))
    assert p.loc[p.died.eq(0),"months"].ge(60).all()
    return d,[50,60,70],1000/5


def nuisance(d,levels):
    g=d.group.to_numpy()
    contrasts=[(g==x).astype(float)-(g==levels[-1]).astype(float) for x in levels[:-1]]
    return np.column_stack([*contrasts,d.loss,d.aux])


def anchors(d,levels,old):
    z=nuisance(d,levels); late=d.age.eq(old).to_numpy(float);r=d.r.to_numpy()
    X=np.column_stack([np.ones(len(d)),late,r,late*r,z]);wt=(d.wt/d.wt.mean()).to_numpy();dt=d.dt.to_numpy();y=d.y.to_numpy()
    penalty=np.r_[np.zeros(4),np.repeat(.5,z.shape[1])]
    def obj(b):
        linear=X@b;mu=dt*np.exp(np.minimum(linear,500))
        return wt@(mu-y*linear)+.5*penalty@(b*b),X.T@(wt*(mu-y))+penalty*b
    init=np.zeros(X.shape[1]);init[0]=np.log((wt@y)/(wt@dt))
    result=minimize(obj,init,jac=True,method="BFGS",options={"gtol":1.e-6})
    assert abs(result.jac).max()<.001
    b=result.x
    # Normalize the stable nuisance at equal group shares, relative weight=.90, zero rate
    # (or at the midpoint of the decade for humans).
    standard=np.exp(nuisance(pd.DataFrame(dict(group=levels,loss=0.,aux=0.)),levels)@b[4:]).mean()
    ref=np.exp([b[0],b[0]+b[1]])*standard
    excess=ref*np.expm1([b[2],b[2]+b[3]])
    return ref,excess,b[4:],standard


def calc(d,ages,unit):
    records=[]
    for fold in sorted(d.fold.unique()):
        tr=d[d.fold!=fold];levels=sorted(d.group.unique())
        refs,ds,b,norm=anchors(tr[tr.age.isin([ages[0],ages[-1]])],levels,ages[-1])
        for mid in ages[1:-1]:
            mask=tr.age.eq(mid)&(abs(14*np.exp(np.log(1.1)*tr.r)-14)<=.5)
            ref=tr[mask]
            e=np.exp(nuisance(ref,levels)@b)/norm
            bg=(ref.wt@ref.y)/(ref.wt@(ref.dt*e))
            position=(bg-refs[0])/(refs[1]-refs[0])
            affine=ds[0]+(ds[1]-ds[0])*position
            hold=d[d.age.eq(mid)&d.fold.eq(fold)]
            offset=np.exp(nuisance(hold,levels)@b)/norm
            X=np.column_stack([np.ones(len(hold)),hold.r])
            v=hazard.poisson(X,np.asarray(hold.wt/hold.wt.mean()),hold.y.to_numpy(),hold.dt.to_numpy()*offset)[0]
            seen=np.exp(v[0])*np.expm1(v[1])
            records.append(dict(fold=fold,age=mid,n=len(hold),events=hold.y.sum(),position=position,bg=bg*unit,
                  affine=affine*unit,observed=seen*unit,error=(affine-seen)*unit,
                  additive=ds[0]*unit,proportional=ds[0]*bg/refs[0]*unit))
    detail=pd.DataFrame(records)
    return detail.groupby("age")[["affine","observed","error","additive","proportional","position","bg"]].mean().stack().rename_axis(["age","metric"]),detail


if __name__=="__main__":
    result=[];folds=[]
    for spec in ["mouse","human"]:
        d,ages,unit=frame(spec)
        main,table=calc(d,ages,unit)
        ci=jack(main,[calc(d[d.fold!=f],ages,unit)[0] for f in d.fold.unique()])
        result.append(ci.reset_index().assign(species=spec));folds.append(table.assign(species=spec))
    save("intermediate",pd.concat(result));save("intermediate_folds",pd.concat(folds))
