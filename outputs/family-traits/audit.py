from pathlib import Path
import sys
import hashlib
import json
import pickle
import numpy as np
import pandas as pd
from test import ROOT, OUT, CACHE, DATA, anatomy, pladias

def main():
    c=pd.read_csv(OUT/'cells.csv')
    p=pd.read_csv(OUT/'predictions.csv')
    s=pd.read_csv(OUT/'scores.csv')
    assert np.allclose(p[['p_down','p_level','p_up']].sum(axis=1),1)
    observed=p[['p_down','p_level','p_up']].to_numpy()-np.eye(3)[p.label.map({'down':0,'level':1,'up':2})]
    assert np.allclose((observed**2).sum(axis=1),p.brier)
    fold=p.groupby(['segment','tolerance','model','family','species']).brier.mean().groupby(['segment','tolerance','model','family']).mean()
    u=fold.groupby(['segment','tolerance','model']).mean().sort_index()
    assert np.allclose(u,s.set_index(['segment','tolerance','model']).sort_index().brier)
    delta=fold.unstack('model')
    delta['added_traits_minus_environment']=delta['environment+traits']-delta.environment
    delta.to_csv(OUT/'family_scores.csv')
    main=c[c.tolerance.eq(.01)]
    pair=main[(main.segment=='stage_plant_climate')&(main.species=='Geum rivale')].sort_values('MatrixPopulation')
    assert pair.environment.nunique()==1
    assert pair[['buds','growth','air_temperature','total_precipitation']].round(10).drop_duplicates().shape[0]==1
    assert set(pair.label)=={'up','down'}
    pair.to_csv(OUT/'geum.csv',index=False)
    prim=pd.read_csv(CACHE/'primate_life_tables.tsv',sep='\t')
    spp=prim.sci_name.str.split().str[:2].str.join(' ').drop_duplicates()
    matches=anatomy().reindex(spp).dropna()
    matches.to_csv(OUT/'primate_anatomy_matches.csv')
    sys.path.append(str(ROOT/'work/g7modules'))
    # Use the project's own trusted cache prepared from COMPADRE.
    with (DATA/'plant.pkl').open('rb') as f:raw=pickle.load(f)
    metadata=raw['metadata'];names=metadata.Genus.astype(str)+' '+metadata.Species.astype(str)
    keep=names.isin(pladias(205).index.intersection(pladias(209).index))&metadata.MatrixCriteriaAge.eq('Yes')
    age=[]
    for i in np.flatnonzero(keep):
        r=metadata.iloc[i]
        age.append(dict(species=names.iloc[i],id=r.MatrixID,study=r.DOI_ISBN,classes=' | '.join(raw['matrixClass'][i].MatrixClassAuthor.astype(str))))
    age=pd.DataFrame(age);age.to_csv(OUT/'plant_age_audit.csv',index=False)
    print('Plant age flag:',len(age),'matrices',age.species.nunique(),'species',len(age.drop_duplicates(['species','study','classes'])),'classifications')
    print('Primate nomenclature matches:',len(matches),'of',len(spp),'species.',matches.index.tolist())
    paths=[ROOT/'outputs/stage-transfer/matrices.csv',DATA/'forest17.csv',DATA/'plantm.csv',DATA/'animalm.csv',DATA/'trait205',DATA/'trait209',next((ROOT/'work/bernard25').glob('5929*')),CACHE/'mosaic_climate.csv',CACHE/'mosaic_main_traits.csv',CACHE/'primate_life_tables.tsv',*CACHE.glob('DataRecord_[23]*csv')]
    animal=main[main.segment=='stage_animal_AmP'].species.unique()
    paths.extend(CACHE/'amp'/(sp.replace(' ','_')+'.m') for sp in animal)
    (OUT/'input_sha256.json').write_text(json.dumps({str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in paths},indent=2))

if __name__=='__main__':main()
