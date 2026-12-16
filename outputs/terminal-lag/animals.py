"""Transfer a delay distribution between disjoint animals, conditional on environment."""
import hashlib
import io
from pathlib import Path
import sys
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
sys.path.insert(0,str(OUT.parent/'three-criteria'))
from predict import project,CONTRASTS
from evaluate import assess

BOOT=2500
MARGIN=np.log(1.25)
METHODS=['lag','immediate','donor_deaths','validation']

def load(species):
    if species=='worm':
        path=ROOT/'work/data28/all_spans.csv.gz'
        assert hashlib.sha256(path.read_bytes()).hexdigest()=='628bc048979e90d65bbde632604e10db9f8e8955ef7638054dce0cfb04ade98f'
        a=pd.read_csv(path).query('control==1').copy()
        assert a.Censored.eq(0).all() and a.status.eq(1).all()
        a['U']=a.movement_cessation.where(a.movement_cessation.gt(0),np.inf)
        a['T']=a.expansion
        a['cell']=a.Experiment+'/'+a.food+'/'+a.temperature.astype(str)
        a['unit']=a.Experiment+'/'+a['Plate.Name']
        a['id']=a.e_wrm
        start,step=6,4
    else:
        path=ROOT/'work/terminal-lag/fly.txt'
        assert hashlib.sha256(path.read_bytes()).hexdigest()=='1d7f45e8d6becd462956c9600580a3e1fcce44bc7cd9348ab282df98889b3866'
        raw=path.read_text().split('# Data from the preliminary')[0]
        a=pd.read_csv(io.StringIO(raw),sep=r'\s+',comment='#')
        assert len(a)==1982
        a=a[a.treatment.between(1,6)&a.sex.isin(['M','F'])].copy()
        a['U']=a.smurf.where(a.smurf.gt(0),np.inf)
        a['T']=a.death
        a['cell']='dye'+a.treatment.astype(str)+'/'+a.population+'/'+a.sex
        a['unit']='fly/'+a.index.astype(str)
        a['id']=a.unit
        start,step=14,10
    assert a.id.is_unique and a.T.shape[0]>0
    assert a.groupby('unit').cell.nunique().max()==1
    units=a[['unit','cell']].drop_duplicates().copy()
    units['key']=units.unit.map(lambda s:hashlib.sha256(('functional-lag38/'+s).encode()).hexdigest())
    units=units.sort_values(['cell','key'])
    units['fold']=units.groupby('cell').cumcount()%3
    return a.merge(units[['unit','fold']],on='unit',validate='m:1'),start,step

def group_sum(x,code,n):
    return np.stack([np.bincount(code,weights=row,minlength=n) for row in x.T],axis=1)

def cell_curves(cal,mark,val,grid,rng,reps):
    # Each row of the weight matrix is shared across ages and methods.
    # Row 0 has unit weights and gives the published point estimates.
    def setup(g):
        codes,names=pd.factorize(g.unit)
        weights=np.vstack([np.ones(len(names)),rng.exponential(size=(reps,len(names)))])
        return codes,len(names),weights
    ac,na,aw=setup(cal); mc,nm,mw=setup(mark); vc,nv,vw=setup(val)
    m=mark.U.to_numpy(); a_u=cal.U.to_numpy()
    hit=np.isfinite(a_u)
    dt=np.maximum(0,cal['T'].to_numpy()[hit]-a_u[hit])
    aw_n=aw@np.bincount(ac[hit],minlength=na)
    mw_n=mw@np.bincount(mc,minlength=nm)
    # P(U_M + D_A > t); unobserved U's remain at infinity.
    kernel=np.zeros((nm,na,len(grid)))
    for j in np.unique(ac[hit]):
        # Source clocks are decimal days. Align ties on the interval boundary.
        lag=np.sort(np.round(dt[ac[hit]==j],8))
        pairs=len(lag)-np.searchsorted(lag,np.round(grid[None,:]-m[:,None],8),side='right')
        kernel[:,j,:]=group_sum(pairs,mc,nm)
    conv=np.einsum('bi,ijt,bj->bt',mw,kernel,aw,optimize=True)/(aw_n*mw_n)[:,None]
    def surviv(values,code,n,w):
        return (w@group_sum(values[:,None]>grid,code,n))/(w@np.bincount(code,minlength=n))[:,None]
    immediate=surviv(m,mc,nm,mw)
    only=surviv(cal['T'].to_numpy(),ac,na,aw)
    obs=surviv(val['T'].to_numpy(),vc,nv,vw)
    return np.stack([conv,immediate,only,obs])

def classify(p):
    return project(np.log(p[:,None]),MARGIN) if np.isfinite(p).all() and (p>0).all() else 'unclear'

def summarize(species,rot,name,s,counts,grid,store,boot):
    curves,windows=store
    with np.errstate(divide='ignore',invalid='ignore'):
        risk=1-s[:,:,1:]/s[:,:,:-1]
    risk[np.abs(risk)<1e-12]=0
    for k,method in enumerate(METHODS):
        for j,t in enumerate(grid[:-1]):
            vals=risk[k,1:,j]
            lo,hi=np.nanquantile(vals,[.025,.975]) if boot and np.isfinite(vals).all() else (np.nan,np.nan)
            curves.append(dict(species=species,rotation=rot,env=name,method=method,age=t,
                     risk=risk[k,0,j],risk_lo=lo,risk_hi=hi,n_validation_at_risk=counts[0,j],
                     deaths_validation=counts[1,j]))
        for window,ix in [('primary',0),('late',3)]:
            p=risk[k,0,ix:ix+4];ref=risk[-1,0,ix:ix+4]
            label=classify(p); verified='unclear'
            enough=counts[0,ix:ix+4].min()>=25 and counts[1,ix:ix+4].min()>=5
            rp=risk[k,1:,ix:ix+4]
            if enough and label!='unclear' and boot and np.isfinite(rp).all() and (rp>0).all():
                contrasts=np.stack([np.log(rp[:,j]/rp[:,i]) for i,j in CONTRASTS],axis=1)
                bounds=np.quantile(contrasts,[.005,.995],axis=0)
                verified=assess(label,*bounds,MARGIN)
            err=np.mean(abs(p-ref))
            entry=dict(species=species,rotation=rot,env=name,method=method,window=window,point=label,
                       interval_class=verified,at_risk_min=int(counts[0,ix:ix+4].min()),mae=err)
            if boot:
                delta=np.mean(abs(rp-risk[-1,1:,ix:ix+4]),axis=1)-np.mean(
                       abs(risk[1,1:,ix:ix+4]-risk[-1,1:,ix:ix+4]),axis=1)
                if np.isfinite(delta).all():
                    entry['mae_minus_immediate_lo'],entry['mae_minus_immediate_hi']=np.quantile(delta,[.025,.975])
            windows.append(entry)

def main():
    curves=[];windows=[];coverage=[];cells=[]
    for species in ['worm','fly']:
        g,start,step=load(species)
        grid=start+step*np.arange(8)
        for rot in range(3):
            reps=BOOT if rot==0 else 0
            rng=np.random.default_rng(11621+rot)
            all_surv=[]; totals=np.zeros((2,7),dtype=int); included=[]
            for name,group in g.groupby('cell'):
                cal,mark,val=[group[group.fold==(rot+i)%3] for i in range(3)]
                eligible=min(len(cal),len(mark),len(val))>0 and np.isfinite(cal.U).any()
                cells.append(dict(species=species,rotation=rot,env=name,eligible=eligible,nA=len(cal),nM=len(mark),
                                  nV=len(val),n_markers_A=int(np.isfinite(cal.U).sum()),n_markers_M=int(np.isfinite(mark.U).sum())))
                if not eligible:continue
                assert set(cal.unit).isdisjoint(mark.unit) and set(mark.unit).isdisjoint(val.unit) and set(cal.unit).isdisjoint(val.unit)
                s=cell_curves(cal,mark,val,grid,rng,reps)
                assert s.min()>-1e-8 and s.max()<1+1e-8 and np.diff(s,axis=2).max()<1e-8
                nums=(val['T'].to_numpy()[:,None]>grid).sum(axis=0)
                cnt=np.stack([nums[:-1],-np.diff(nums)])
                if rot==0:summarize(species,rot,name,s,cnt,grid,(curves,windows),False)
                all_surv.append(s);totals+=cnt;included.append(group)
            h=pd.concat(included); lag=h['T']-h.U
            good=np.isfinite(h.U)
            coverage.append(dict(species=species,rotation=rot,n_total=len(g),env_total=g.cell.nunique(),
                n_analyzed=len(h),env_included=h.cell.nunique(),nA=int(h.fold.eq(rot).sum()),
                nM=int(h.fold.eq((rot+1)%3).sum()),nV=int(h.fold.eq((rot+2)%3).sum()),
                detected=int(good.sum()),no_marker=int((~good).sum()),strictly_before=int((lag[good]>0).sum()),
                same_day_or_time=int((lag[good]==0).sum()),after=int((lag[good]<0).sum()),
                median_lag_nonneg=lag[good].clip(lower=0).median(),p90_lag_nonneg=lag[good].clip(lower=0).quantile(.9)))
            summarize(species,rot,'all',np.mean(all_surv,axis=0),totals,grid,(curves,windows),bool(reps))
    for name,obj in [('animal_curves',curves),('performance',windows),('coverage',coverage),('environment',cells)]:
        pd.DataFrame(obj).to_csv(OUT/(name+'.csv'),index=False)
    print(pd.DataFrame(coverage).query('rotation==0').to_string(index=False))
    print(pd.DataFrame(windows).query("env=='all' and rotation==0")[['species','window','method','point','interval_class','mae','at_risk_min']].to_string(index=False))

if __name__=='__main__':main()
