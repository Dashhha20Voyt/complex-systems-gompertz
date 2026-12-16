"""First passage to loss of vigorous locomotion and subsequent mortality, by environment."""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t as student

OUT=Path(__file__).resolve().parent
RAW=OUT.parents[1]/'work/three-wave-reserve/oswal.zip'


def source():
    file=OUT/'paired-worms.csv.gz'
    if file.exists():return pd.read_csv(file)
    with zipfile.ZipFile(RAW) as z:
        assert z.comment.decode()=='ce9208276dc2fdaad860911da74a393b44d459ad'
        f=pd.read_csv(z.open(next(n for n in z.namelist() if n.endswith('/all_spans.csv.gz'))),compression='gzip')
    f=f[f.Experiment.isin(['four_temp_scaling','eat2_wt_20c'])].copy()
    assert f.e_wrm.is_unique and f.Censored.eq(0).all() and f.status.eq(1).all()
    assert f[['slow_age','expansion','unobserved_period']].notna().all().all()
    f=f[['Experiment','group','temperature','food','Device','Plate.Name','e_wrm','slow_age','expansion','unobserved_period']]
    f.to_csv(file,index=False)
    return f


def metrics(g,origin):
    b=g.slow_age.to_numpy()-origin
    s=np.array([g.expansion.gt(t).mean() for t in (10,15,20)])
    with np.errstate(divide='ignore',invalid='ignore'):
        h=-np.diff(np.log(s))/5
        ratio=h[1]/h[0]
    excess=(s[1]/s[0])**(19/7)-s[2]/s[1] if s[1]>0 else np.nan
    return dict(invcv=b.mean()**2/np.var(b,ddof=1),mean_vmc=b.mean(),sd_vmc=b.std(ddof=1),
           before=g.slow_age.lt(g.expansion).mean(),m1=h[0],m2=h[1],ratio=ratio,
           B=h[1]-(19/7)*h[0],risk_excess=excess)


def main():
    all_data=source()
    results=[];predictions=[]
    for (experiment,name),g in all_data.groupby(['Experiment','group']):
        for origin in [0,3]:
            # At the common landmark require observation to have started and both events
            # still to lie ahead. Diagnostic for delayed entry relative to adult day zero.
            f=g if origin==0 else g[(g.unobserved_period<=origin)&(g.slow_age>origin)&(g.expansion>origin)]
            devices=sorted(f.Device.unique())
            params=metrics(f,origin)
            drop=pd.DataFrame([metrics(f[f.Device!=d],origin) for d in devices])
            row=dict(experiment=experiment,group=name,food=f.food.iloc[0],temperature=f.temperature.iloc[0],
                n=len(f),devices=len(devices),origin=origin,plates=f['Plate.Name'].nunique(),
                ties=(f.slow_age==f.expansion).sum(),reverse=(f.slow_age>f.expansion).sum(),
                d1=f.expansion.between(10,15,inclusive='right').sum(),
                d2=f.expansion.between(15,20,inclusive='right').sum(),**params)
            for key in ['invcv','B','ratio','risk_excess']:
                positive=key in ('invcv','ratio')
                rep=np.log(drop[key]) if positive else drop[key]
                scale=np.log(params[key]) if positive else params[key]
                se=rep.std(ddof=1)*(len(devices)-1)/np.sqrt(len(devices))
                for tag,ncomparisons in [('nom',1),('adj',4)]:
                    radius=student.ppf(1-.025/ncomparisons,len(devices)-1)*se
                    limits=np.array([scale-radius,scale+radius])
                    if positive:limits=np.exp(limits)
                    row[key+'_'+tag+'_lo'],row[key+'_'+tag+'_hi']=limits
            results.append(row)
            if origin==0:
                for d in devices:
                    tr=f[f.Device!=d]
                    te=f[f.Device==d]
                    predictor=metrics(tr,0)['invcv']
                    m=metrics(te,0)
                    predictions.append(dict(experiment=experiment,group=name,holdout=d,n=len(te),
                       train_invcv=predictor,B=m['B'],test_ratio=m['ratio'],
                       risk_excess=m['risk_excess'],alive_at20=te.expansion.gt(20).sum(),
                       risk_match=((predictor>3)==(m['risk_excess']>0)) if np.isfinite(m['risk_excess']) else np.nan,
                       d1=te.expansion.between(10,15,inclusive='right').sum(),
                       d2=te.expansion.between(15,20,inclusive='right').sum(),
                       match=((predictor>3)==(m['B']>0)) if np.isfinite(m['B']) else np.nan))
    r=pd.DataFrame(results)
    r.to_csv(OUT/'worm_results.csv',index=False)
    pd.DataFrame(predictions).to_csv(OUT/'worm_holdout.csv',index=False)
    print(r.query('origin==0')[['group','n','invcv','invcv_adj_lo','ratio','B_adj_lo','B_adj_hi','d1','d2','before']].round(4).to_string(index=False))


if __name__=='__main__':main()
