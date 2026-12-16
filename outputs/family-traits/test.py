"""Leave out the whole family. Predict finite-window shapes, with separate sources of age."""
from pathlib import Path
import re
import json
import hashlib
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.optimize import minimize
from known_age import duke

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
DATA = ROOT/'work/g7src'
CACHE = ROOT/'work/family-traits'
LABELS = ['down','level','up']
MODELS = ['frequency','environment','traits','environment+traits']

def pladias(i):
    with zipfile.ZipFile(DATA/f'trait{i}') as z:
        strings=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        rows=ET.fromstring(z.read('xl/worksheets/sheet1.xml')).find('{*}sheetData')
        items=[]
        for row in rows:
            values={c.get('r')[0]:strings[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v') for c in row if c.findtext('{*}v') is not None}
            items.append((values.get('A'),values.get('B')))
        assert items[0] == ('Taxon','mean')
    return pd.to_numeric(pd.Series(dict(items[1:])),errors='coerce').dropna()

def anatomy():
    with zipfile.ZipFile(next((ROOT/'work/bernard25').glob('5929*'))) as z:
        a = pd.read_csv(z.open(z.namelist()[0])).drop_duplicates()
    a['species']=a.SpeciesAccepted.str.replace('_',' ')
    return a[~a.species.duplicated(keep=False)].set_index('species')[['Renal','Lymph']].dropna().astype(str)

def amp_growth():
    # Only numbers explicitly entered as data, paired units, bibliographies and compatible labels.
    out=[]
    for path in sorted((CACHE/'amp').glob('*.m')):
        raw=path.read_text(encoding='latin1')
        for p,i,units,power in [('Lp','Li','cm',1),('Wwp','Wwi','g',1/3)]:
            pair=[]
            for key in [p,i]:
                m=re.search(r'^\s*data\.'+key+r'\s*=\s*([\d.]+)\s*;([^\n]*)',raw,re.M)
                if not m: break
                line=m[2].strip()
                if not re.search(r'units\.'+key+r"\s*=\s*'"+units+r"'",line): break
                ref=re.search(r'bibkey\.'+key+r'\s*=\s*([^;]+)',line)
                label=re.search(r'label\.'+key+r"\s*=\s*'([^']+)'",line)
                if not ref or not label or re.search('guess|assum|guesstim|estimated from|arbitrary',line,re.I): break
                if re.search(r'\bmale\b',label[1],re.I): break
                if key==p and not re.search('puberty|matur|first repro',label[1],re.I): break
                if key==i and not re.search('ultimate|maximum|maximal|asymptot',label[1],re.I): break
                pair.append((float(m[1]),label[1],ref[1]))
            if len(pair)!=2 or not (0<pair[0][0]<=pair[1][0]): continue
            if p=='Lp':
                types=r'fork|carapace|total|standard|snout.vent|disc|shell|mantle|head.body'
                a,b=(set(re.findall(types,v[1].lower())) for v in pair)
                if a and b and not a.intersection(b): continue
            out.append((path.stem.replace('_',' '),power*np.log(pair[1][0]/pair[0][0]),p,*pair[0],*pair[1]))
            break
    table=pd.DataFrame(out,columns=['species','growth','kind','maturity_value','maturity_label','maturity_ref','upper_value','upper_label','upper_ref'])
    table.to_csv(OUT/'animal_growth_audit.csv',index=False)
    return table.set_index('species').growth

def stage_profiles():
    m=pd.read_csv(ROOT/'outputs/stage-transfer/matrices.csv')
    m=m[m.t.eq(5)].copy()
    meta=pd.concat([pd.read_csv(DATA/(k+'m.csv')).assign(db=k) for k in ['plant','animal']],ignore_index=True)
    fields=['MatrixID','db','MatrixPopulation','Ecoregion','Country','StudiedSex','Lat','Lon']
    m=m.merge(meta[fields].rename(columns={'MatrixID':'id'}),on=['db','id'],validate='one_to_one')
    cl=pd.read_csv(CACHE/'mosaic_climate.csv')[['db','MatrixID','air_temperature','total_precipitation']].rename(columns={'MatrixID':'id'})
    cl['db']=cl.db.map({'compadre':'plant','comadre':'animal'})
    m=m.merge(cl,on=['db','id'],how='left',validate='one_to_one')
    # Omit composite locality names if a constituent is also present in the same study.
    skip=[]
    for _,g in m.groupby(['db','species','study']):
        sites=set(g.MatrixPopulation.dropna().str.strip())
        skip += [i for i,site in g.MatrixPopulation.dropna().items() if ';' in site and any(part.strip() in sites for part in site.split(';'))]
    m=m.drop(index=skip)
    m['environment']=m.Ecoregion.fillna('unknown')
    site=['db','species','family','study','Country','MatrixPopulation','Lat','Lon','StudiedSex','environment']
    rows=[]
    for key,g in m.groupby(site,dropna=False):
        individual=g[g.kind.eq('Individual')]
        use=individual if len(individual) else g
        # Each fixed matrix is one projected environment, then average the survival curves.
        s=np.mean([np.array(json.loads(v)).mean(axis=1) for v in use.survival],axis=0)
        q=1-s[1:]/s[:-1]
        rows.append(dict(zip(site,key),qs=q,matrices=len(use),matrix_ids='|'.join(use.id.astype(str)),air_temperature=use.air_temperature.mean(),total_precipitation=use.total_precipitation.mean()))
    return pd.DataFrame(rows)

def forest():
    d=pd.read_csv(DATA/'forest17.csv')
    d=d[d.TOTAGE.between(100,249)].copy()
    traitplots={p for p in d.cluster.unique() if int(hashlib.sha256(('family-traits:'+p).encode()).hexdigest(),16)%2==0}
    hist=d[d.cluster.isin(traitplots)&d['sample'].eq('history')&d.log_stems.notna()].copy()
    hist['growth']=hist.ld_gain-hist.ld_loss
    hist['buds']=hist.log_stems.gt(0).astype(float)
    traits=hist.groupby('species').agg(growth=('growth','median'),buds=('buds','mean'),n_trait=('buds','size'),plots=('cluster','nunique'))
    traits=traits[(traits.n_trait>=10)&(traits.plots>=3)]
    obs=d[~d.cluster.isin(traitplots)&d['sample'].eq('stems')].copy()
    obs['older']=obs.TOTAGE.ge(150)
    meta=pd.read_csv(DATA/'plantm.csv')
    fam=meta.dropna(subset=['Family']).drop_duplicates('Genus').set_index('Genus').Family.to_dict()
    # Accepted family for genera absent from COMPADRE (USDA PLANTS).
    fam.update({'Juniperus':'Cupressaceae','Pinus':'Pinaceae','Quercus':'Fagaceae','Cercocarpus':'Rosaceae','Prosopis':'Fabaceae','Acer':'Sapindaceae'})
    rows=[]
    for (sp,state),g in obs[obs.species.isin(traits.index)].groupby(['species','state']):
        gr=list(g.groupby('older'))
        if len(gr)!=2 or min(len(v) for _,v in gr)<15:continue
        # Constant within-bin annual hazard, interval-censored death in the inventory interval.
        from scipy.optimize import minimize_scalar
        def q(h):
            dt=h.dt.to_numpy(); y=h.y.to_numpy()
            if not y.any():return 0.
            f=lambda a: -np.sum(y*np.log(-np.expm1(-a*dt))-(1-y)*a*dt)
            rate=minimize_scalar(f,bounds=(1e-10,3.),method='bounded').x
            return -np.expm1(-rate)
        if sp.split()[0] not in fam:continue
        rows.append(dict(species=sp,family=fam[sp.split()[0]],environment=state,qs=np.array([q(v) for _,v in gr]),n_young=len(gr[0][1]),n_old=len(gr[1][1]),study='FIA',**traits.loc[sp].to_dict()))
    return pd.DataFrame(rows)

def classify(q,tol):
    if np.ptp(q)<=tol+1e-10:return 'level'
    if q[-1]-q[0]>tol and np.min(np.diff(q))>=-tol:return 'up'
    if q[0]-q[-1]>tol and np.max(np.diff(q))<=tol:return 'down'
    return 'mixed'

def design(train,test,num,cat):
    x=[];y=[]
    w=weights(train)
    for key in num:
        mean=np.average(train[key],weights=w);std=np.sqrt(np.average((train[key]-mean)**2,weights=w))
        if std>1e-9:
            x.append((train[key].to_numpy()-mean)/std)
            y.append((test[key].to_numpy()-mean)/std)
    for key in cat:
        seen=test[key].isin(train[key].unique()).to_numpy()
        for val in sorted(train[key].unique()):
            c=train[key].eq(val).astype(float);mean=np.average(c,weights=w)
            if mean>=1-1e-10:continue
            x.append(c-mean);y.append(np.where(seen,test[key].eq(val).astype(float)-mean,0.))
    return np.column_stack([np.ones(len(train)),*x]),np.column_stack([np.ones(len(test)),*y])

def weights(d):
    cells=d.groupby(['family','species']).species.transform('size')
    species=d.groupby('family').species.transform('nunique')
    return np.asarray(1/(cells*species))

def score(d,block,tol,num,cat):
    d=d.copy();d['label']=[classify(q,tol) for q in d.qs]
    d['segment']=block;d['tolerance']=tol
    all_cells=d.copy();d=d[d.label!='mixed'].reset_index(drop=True)
    pred=[]
    if d.family.nunique()<2:return all_cells,pd.DataFrame()
    for family,test in d.groupby('family'):
        train=d[d.family.ne(family)]
        assert not set(train.species)&set(test.species)
        w=weights(train);target=np.eye(3)[train.label.map(LABELS.index)]
        models=MODELS+(['environment+traits+interactions'] if len(num)+len(cat)>=2 else [])
        for model in models:
            use_traits='traits' in model
            cols=(['environment'] if 'environment' in model else [])+(cat if use_traits else [])
            continuous=(['air_temperature','total_precipitation'] if 'environment' in model and block.endswith('_climate') else [])+(num if use_traits else [])
            x,xt=design(train,test,continuous,cols)
            if model.endswith('interactions'):
                terms=[design(train,test,[k],[]) for k in num]+[design(train,test,[],[k]) for k in cat]
                for j,(left,left_test) in enumerate(terms):
                    for right,right_test in terms[j+1:]:
                        for a in range(1,left.shape[1]):
                            for b in range(1,right.shape[1]):
                                x=np.column_stack([x,left[:,a]*right[:,b]])
                                xt=np.column_stack([xt,left_test[:,a]*right_test[:,b]])
            # One equal unit per training family, fixed ridge; one pseudo-count per class.
            def cost(flat):
                b=flat.reshape(x.shape[1],3);p=softmax(x@b,axis=1);prior=softmax(b[0])
                ll=-np.sum(w[:,None]*target*np.log(p.clip(1e-200))) - np.log(prior.clip(1e-200)).sum()
                grad=x.T@(w[:,None]*(p-target));grad[0]+=3*prior-1;grad[1:]+=b[1:]
                return ll+0.5*(b[1:]**2).sum(),grad.ravel()
            opt=minimize(cost,np.zeros(x.shape[1]*3),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'gtol':1e-8})
            assert opt.success,opt.message
            proba=softmax(xt@opt.x.reshape(-1,3),axis=1)
            for (_,r),p in zip(test.iterrows(),proba):
                pred.append(dict(segment=block,tolerance=tol,family=family,species=r.species,study=r.study,environment=r.environment,label=r.label,model=model,forecast=LABELS[np.argmax(p)],p_down=p[0],p_level=p[1],p_up=p[2],brier=sum((p-np.eye(3)[LABELS.index(r.label)])**2)))
    return all_cells,pd.DataFrame(pred)

def main():
    stages=stage_profiles()
    plants=stages[stages.db=='plant'].join(pladias(205).rename('buds'),on='species').join(pladias(209).rename('growth'),on='species').dropna(subset=['buds','growth']).copy()
    plants['buds']=np.log1p(plants.buds);plants['growth']=np.log1p(100*plants.growth)
    animals=stages[stages.db=='animal'].join(anatomy(),on='species').dropna(subset=['Renal','Lymph'])
    amp=animals.join(amp_growth(),on='species').dropna(subset=['growth'])
    mos=pd.read_csv(CACHE/'mosaic_main_traits.csv')
    mos['species']=mos.specieslist.str.replace('_',' ').str.strip()
    growth=mos[mos.growthdet.isin(['Determinate','Indeterminate'])].drop_duplicates('species').set_index('species').growthdet
    animals=animals.join(growth,on='species').dropna(subset=['growthdet'])
    blocks=[('stage_plant',plants,['buds','growth'],[]),('stage_animal_AmP',amp,['growth'],['Renal','Lymph']),('stage_animal_MOSAIC',animals,[],['Renal','Lymph','growthdet']),('field_age_tree',forest(),['buds','growth'],[])]
    blocks.append(('known_age_Duke_growth_only',duke(),['growth'],[]))
    blocks.append(('known_age_Duke_5_11',duke(chronological=True),['growth'],[]))
    for name,g,num,cat in blocks[:2]:
        climate=g[g.environment.ne('unknown')].dropna(subset=['air_temperature','total_precipitation'])
        blocks.append((name+'_climate',climate,num,cat))
    cells=[];preds=[]
    for name,g,num,cat in blocks:
        print(name,len(g),g.species.nunique(),g.family.nunique(),flush=True)
        for tol in [.005,.01,.02]:
            c,p=score(g,name,tol,num,cat);cells.append(c);preds.append(p)
    cells=pd.concat(cells,ignore_index=True);cells['qs']=cells.qs.map(lambda v:json.dumps(v.tolist()))
    cells.to_csv(OUT/'cells.csv',index=False)
    preds=pd.concat(preds,ignore_index=True);preds.to_csv(OUT/'predictions.csv',index=False)
    out=[]
    for keys,g in preds.groupby(['segment','tolerance','model']):
        w=weights(g);available=[k for k in LABELS if k in set(g.label)]
        acc=np.average(g.forecast.eq(g.label),weights=w)
        balanced=np.mean([np.average(g[g.label==k].forecast.eq(k),weights=w[g.label.eq(k)]) for k in available])
        out.append(dict(zip(['segment','tolerance','model'],keys),families=g.family.nunique(),species=g.species.nunique(),cells=len(g),brier=np.average(g.brier,weights=w),accuracy=acc,balanced=balanced,**g.label.value_counts().to_dict()))
    summary=pd.DataFrame(out)
    summary.to_csv(OUT/'scores.csv',index=False)
    print(summary[summary.tolerance==.01].round(3).to_string(index=False))

if __name__=='__main__':main()
