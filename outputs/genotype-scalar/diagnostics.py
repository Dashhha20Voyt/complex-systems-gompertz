from check import *
from scipy.special import logit


def mle(ref,m,entry=0):
    p=m[m.D>m.B+entry]
    b=p.B.to_numpy()
    r=(p.D-p.B).to_numpy()
    return len(p)/np.sum(ref.H(b,r)-ref.H(b,entry))


def early_feature(x):
    # Among animals demonstrably alive at the one-day examination.
    seen=x[x.D>x.B+1]
    cnt=(seen.M<=seen.B+1).sum()
    return logit((cnt+.5)/(len(seen)+1)),len(seen),cnt


def main():
    f=source()
    base={k:(x[x.mutant==0],x[x.mutant==1]) for k,x in f.groupby('label')}
    sensitivities=[]; run=[]; physiol=[]; after=[]; calibr=[]
    for spec in ['mono','fine','flexible','lag_only']:
        refs={k:Reference(base[k][0],spec) for k in ['eat-2 A','eat-2 B']}
        levels={k:mle(refs[k],base[k][1]) for k in refs}
        for src,dst in [('eat-2 A','eat-2 B'),('eat-2 B','eat-2 A')]:
            w,m=base[dst]
            for tag,te in m.groupby('scanner'):
                ref=Reference(w[w.scanner!=tag],spec)
                out=score(ref,{'theta':levels[src]},'ph',None,te)
                sensitivities.append(dict(spec=spec,source=src,target=dst,scanner=tag,theta=levels[src],**out))
                if spec=='mono':
                    p=te[te.D>te.B]
                    z=levels[src]*ref.H(p.B.to_numpy(),(p.D-p.B).to_numpy())
                    for q in [.25,.5,.75,.9]:
                        calibr.append(dict(source=src,scanner=tag,n=len(p),nominal=q,
                                    observed=np.mean(z<=-np.log(1-q))))
    for name in ['eat-2 A','eat-2 B']:
        w,m=base[name]
        z=[]
        for dev in set(w.scanner)|set(m.scanner):
            z.append(np.log(mle(Reference(w[w.scanner!=dev]),m[m.scanner!=dev])))
        se=np.std(z,ddof=1)*(len(z)-1)/np.sqrt(len(z))
        value=mle(Reference(w),m)
        err=student.ppf(.975,len(z)-1)*se
        run.append(dict(label=name,devices=len(z),theta=value,lo=value*np.exp(-err),hi=value*np.exp(err)))
    for name,(w,m) in base.items():
        ref=Reference(w)
        wm,nw,cw=early_feature(w)
        mm,nm,cm=early_feature(m)
        physiol.append(dict(label=name,theta_after_1=mle(ref,m,1.),marker=mm-wm,
                          n_wt=nw,stopped_wt=cw,n_mutant=nm,stopped_mutant=cm))
    df=pd.DataFrame(physiol).set_index('label')
    for name,(w,m) in base.items():
        tr=df.drop(index='eat-2 B').drop(index='eat-2 A' if name=='eat-2 B' else name)
        y=np.log(tr.theta_after_1)
        predicted=np.exp(np.polyval(np.polyfit(tr.marker,y,1),df.loc[name,'marker']))
        ref=Reference(w)
        for tag,sub in m[m.D>m.B+1].groupby('scanner'):
            b=sub.B.to_numpy()
            r=(sub.D-sub.B).to_numpy()-1
            inc=ref.H(b,LAG[:,None]+1)-ref.H(b,1)
            for method,theta in [('early_marker',predicted),('geometric_mean',np.exp(y.mean())),('unit',1.)]:
                s=np.exp(-theta*inc).mean(axis=1)
                after.append(dict(label=name,scanner=tag,n=len(sub),method=method,theta=theta,
                                  R_mae=errors(s,empirical(r,LAG),LAG)))
    for name,data in [('sensitivity',sensitivities),('uncertainty',run),('early-marker-fit',physiol),
                      ('early-marker-test',after),('quantile-calibration',calibr)]:
        pd.DataFrame(data).to_csv(OUT/(name+'.csv'),index=False)
    # Independent quadrature check of clipped additive hazard and unit consistency.
    from scipy.integrate import quad
    ref=Reference(base['eat-2 A'][0])
    for b,r,delta in [(7.,5.2,-.20),(16.,2.7,-.20),(20.,4.,.1)]:
        integral=quad(lambda u:max(ref.hazard(b,u)+delta,0.),0,r,epsabs=1e-8,limit=200)[0]
        assert np.isclose(integral,ref.H_shift(np.array([b]),np.array([r]),delta)[0],atol=2e-6)


if __name__=='__main__':main()
