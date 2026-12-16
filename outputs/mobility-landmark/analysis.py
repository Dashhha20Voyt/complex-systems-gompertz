"""Reproduce the fixed-age comparison, external transfers and window diagnostics."""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t as student, ks_2samp

OUT = Path(__file__).resolve().parent
MAIN = ['eat2_wt_20c','four_temp_scaling']
EXTRA = {'daf2_age1_25C':'QZ120','nuo6_hif1_21_to_27C':'MQ1333',
         'wt_glp1_arrest_lifespan':'glp-1 Fed','stirred_lifespan':'HT1593'}


def load():
    path = OUT/'input.csv.gz'
    if path.exists():
        return pd.read_csv(path)
    with zipfile.ZipFile(OUT.parents[1]/'work/three-wave-reserve/oswal.zip') as archive:
        assert archive.comment.decode()=='ce9208276dc2fdaad860911da74a393b44d459ad'
        name=next(n for n in archive.namelist() if n.endswith('/all_spans.csv.gz'))
        data=pd.read_csv(archive.open(name),compression='gzip')
    f=data[data.Experiment.isin(MAIN+list(EXTRA))].copy()
    assert f.Censored.eq(0).all() and f.status.eq(1).all()
    f=f.rename(columns={'slow_age':'B','movement_cessation':'M','expansion':'D',
                        'Plate.Name':'plate','Device':'scanner'})
    f=f[['Experiment','group','plate','scanner','e_wrm','B','M','D']]
    assert f[['B','M','D']].notna().all().all()
    f.to_csv(path,index=False)
    return f


def sf(x,t):
    return 1-np.searchsorted(np.sort(x),t,side='right')/len(x)


def convolution(entries, residual, t, scale=1):
    return sf(np.maximum(residual,0)*scale, np.array(t)[:,None]-np.array(entries)).mean(axis=1)


def weighted(rows):
    return np.average(rows[['short','long']],axis=0,weights=rows.n)


def jk(full, deleted):
    deleted=np.array(deleted)
    n=len(deleted)
    se=deleted.std(ddof=1)*(n-1)/np.sqrt(n)
    width=student.ppf(.975,n-1)*se
    return full-width,full+width


def prepared(f, age, clock):
    landmark=age if clock=='age' else f.B+age
    a=f[(f.D>landmark)&(f.B<=landmark)].copy()
    at=age if clock=='age' else a.B+age
    # Compare duration at fixed chronological age or attained age at fixed duration.
    a['u']=at-a.B if clock=='age' else at
    a['long']=(a.u>a.groupby('plate').u.transform('median')).astype(int)
    a['weak_lost']=(a.M<=at).astype(int)
    a['death']=(a.D<=at+2).astype(int)
    return a[a.groupby('plate').long.transform('nunique')==2],len(a)


def contrast(f, age, rng, clock='age'):
    a,eligible=prepared(f,age,clock)
    tab=a.groupby(['scanner','plate','long']).death.agg(['size','sum']).unstack('long')
    if tab.empty:
        return {},[],[]
    rates=tab['sum']/tab['size']
    rows=pd.DataFrame({'short':rates[0],'long':rates[1],'n':tab['size'].sum(axis=1),
                       'n0':tab['size'][0],'n1':tab['size'][1],
                       'd0':tab['sum'][0],'d1':tab['sum'][1]}).reset_index()
    short,long=weighted(rows)
    effect=long-short
    devices=rows.scanner.unique()
    delete=[np.diff(weighted(rows[rows.scanner!=s]))[0] for s in devices] if len(devices)>1 else []
    lo,hi=jk(effect,delete) if len(delete)>1 else (np.nan,np.nan)
    expected=rows.d0+rows.d1
    # Conditional on each plate's allocation and total deaths; test of within-plate exchangeability.
    sim=rng.hypergeometric(expected,rows.n-expected,rows.n1,size=(19999,len(rows)))
    simulated=((sim/rows.n1.to_numpy()-(expected.to_numpy()-sim)/rows.n0.to_numpy()) @ rows.n.to_numpy())/rows.n.sum()
    p=(1+(abs(simulated)>=abs(effect)-1e-12).sum())/(1+len(simulated))
    summary=dict(age=age,eligible=eligible,n=len(a),plates=len(rows),
                 scanners=len(devices),short=short,long=long,difference=effect,jack_lo=lo,jack_hi=hi,
                 p=p,short_median_u=a.loc[a.long==0,'u'].median(),long_median_u=a.loc[a.long==1,'u'].median(),
                 positive_scanners=sum(np.diff(weighted(rows[rows.scanner==s]))[0]>0 for s in devices))
    return summary,rows.to_dict('records'),individual_predictions(a) if clock=='age' else []


def individual_predictions(a):
    out=[]
    for scanner,te in a.groupby('scanner'):
        tr=a[a.scanner!=scanner]
        if not len(tr):
            continue
        base=(tr.death.sum()+.5)/(len(tr)+1)
        for label,keys in [('age',[]),('age+duration',['long']),('age+two_markers',['long','weak_lost'])]:
            pred=np.full(len(te),base)
            if keys:
                # Jeffreys half counts; empty cells fall back to the training age-only rate.
                for values,sub in tr.groupby(keys):
                    mask=np.ones(len(te),dtype=bool)
                    for key,v in zip(keys,values):
                        mask &= te[key].to_numpy()==v
                    pred[mask]=(sub.death.sum()+.5)/(len(sub)+1)
            out.append(dict(scanner=scanner,model=label,n=len(te),brier=np.mean((pred-te.death)**2),
                            observed=te.death.mean(),predicted=pred.mean()))
    return out


def residual_windows(f):
    r=(f.D-f.B).to_numpy()
    r=r[r>0]  # The observed group alive immediately after entry.
    counts=np.array([(r>x).sum() for x in (0,2,4,6,8)])
    with np.errstate(divide='ignore',invalid='ignore'):
        h=-np.diff(np.log(counts/counts[0]))/2
        ratio=h[1:]/h[:-1]
    return counts,h,ratio


def heldout_windows(f):
    rows=[]
    for dev,te in f.groupby('scanner'):
        tr=f[f.scanner!=dev]
        for label,ts in [('fixed',np.array([10.,15.,20.])),
                         ('donor_quartiles',np.quantile(tr.D,[.25,.50,.75]))]:
            observed=sf(te.D,ts)
            predicted=convolution(te.B,tr.D-tr.B,ts)
            for mode,s in [('observed',observed),('convolution',predicted)]:
                with np.errstate(divide='ignore',invalid='ignore'):
                    h=-np.diff(np.log(s))/np.diff(ts)
                    ratio=h[1]/h[0]
                rows.append(dict(scanner=dev,window=label,type=mode,n=len(te),
                                 t1=ts[0],t2=ts[1],t3=ts[2],s1=s[0],s2=s[1],s3=s[2],
                                 m1=h[0],m2=h[1],ratio=ratio))
    return rows


def transfers(f):
    rows=[]
    for exp,mutant in EXTRA.items():
        sub=f[f.Experiment==exp]
        control=sub[sub.group!=mutant]
        target=sub[sub.group==mutant]
        assert sub.group.nunique()==2
        for dev,te in target.groupby('scanner'):
            tr=control[control.scanner!=dev]
            isolated=bool(len(tr))
            if not isolated:
                tr=control
            assert set(tr.e_wrm).isdisjoint(te.e_wrm)
            t=np.arange(0.,30.01,.25)
            r0=tr.D-tr.B
            r1=te.D-te.B
            scale=te.B.mean()/tr.B.mean()
            raw=convolution(te.B,r0,t)
            scaled=convolution(te.B,r0,t,scale)
            truth=sf(te.D,t)
            rows.append(dict(experiment=exp,mutant=mutant,scanner=dev,n=len(te),
                donor_n=len(tr),different_scanner=isolated,
                control_scaled_mean=r0.mean()/tr.B.mean(),mutant_scaled_mean=r1.mean()/te.B.mean(),
                ks_distance=ks_2samp(r0/tr.B.mean(),r1/te.B.mean()).statistic,
                mae_raw=np.trapezoid(abs(raw-truth),t)/30,
                mae_scaled=np.trapezoid(abs(scaled-truth),t)/30))
    return rows


def main():
    f=load()
    main_groups=f[f.Experiment.isin(MAIN)]
    assert len(main_groups)==5604 and main_groups.e_wrm.is_unique
    rng=np.random.default_rng(140216)
    estimates,plates,forecasts,hazards,windows,markers=[],[],[],[],[],[]
    for group,g in main_groups.groupby('group'):
        for age in [14,10,12,16,18,20]:
            est,pt,pr=contrast(g,age,rng)
            if not est:
                continue
            estimates.append(dict(group=group,**est))
            plates.extend(dict(group=group,age=age,**x) for x in pt)
            forecasts.extend(dict(group=group,age=age,**x) for x in pr)
        markers.append(dict(group=group,n=len(g),M_before_B=(g.M<g.B).sum(),
                            M_after_D=(g.M>g.D).sum(),M_equals_D=(g.M==g.D).sum(),
                            M_lead_at_least_2d=((g.D-g.M)>=2).sum(),median_D_minus_M=(g.D-g.M).median()))
        counts,h,ratios=residual_windows(g)
        for j,c in enumerate([3,5/3,7/5]):
            diff=h[j+1]-c*h[j]
            deltas=[]
            for dev in g.scanner.unique():
                _,hh,_=residual_windows(g[g.scanner!=dev])
                deltas.append(hh[j+1]-c*hh[j])
            lo,hi=jk(diff,deltas) if np.isfinite(deltas).all() else (np.nan,np.nan)
            hazards.append(dict(group=group,start=2*j,n0=counts[j],n2=counts[j+1],
                                n4=counts[j+2],h1=h[j],h2=h[j+1],ratio=ratios[j],
                                ceiling=c,diff=diff,lo=lo,hi=hi))
        windows.extend(dict(group=group,**x) for x in heldout_windows(g))
    for name,rows in [('contrast',estimates),('plate-counts',plates),('out-of-scanner',forecasts),
                      ('phase-bound',hazards),('survival-windows',windows),('second-marker',markers),
                      ('external',transfers(f))]:
        pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
    # Aggregate predictions over the same group of worms as the observed curve at fixed ages.
    w=pd.DataFrame(windows)
    fixed=[]
    for (group,typ),d in w[w.window=='fixed'].groupby(['group','type']):
        s=np.average(d[['s1','s2','s3']],weights=d.n,axis=0)
        h=-np.diff(np.log(s))/5
        fixed.append(dict(group=group,type=typ,S10=s[0],S15=s[1],S20=s[2],
                          m1=h[0],m2=h[1],ratio=h[1]/h[0]))
    pd.DataFrame(fixed).to_csv(OUT/'fixed-ages.csv',index=False)
    reverse=[]
    for group,g in main_groups.groupby('group'):
        for day in [2,1,4,6]:
            est,_,_=contrast(g,day,rng,clock='duration')
            if est:
                reverse.append(dict(group=group,**est))
    pd.DataFrame(reverse).rename(columns={'age':'days_since_B','short':'younger',
                'long':'older','short_median_u':'younger_median_age',
                'long_median_u':'older_median_age'}).to_csv(OUT/'fixed-duration.csv',index=False)


if __name__=='__main__':
    main()
