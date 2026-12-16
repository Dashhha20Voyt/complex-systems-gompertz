"""Create reduced study tables. Only required for reconstruction from original sources."""
import sys,io,zipfile,hashlib
from pathlib import Path
import pandas as pd
D=Path(__file__).resolve().parent
def prepare(source,mouse):
    sys.path.extend(str(f) for f in mouse.glob('*.whl'))
    import rdata
    z=zipfile.ZipFile(source/'coral.zip')
    c=pd.read_csv(z.open(next(n for n in z.namelist() if 'tracking_data' in n)))
    c[['Colony Number','Day','Category','Presence of BBD']].to_csv(D/'coral.csv',index=False)
    z=zipfile.ZipFile(source/'inputs.zip')
    p=pd.read_csv(z.open('Size and Physiology Data.csv'),sep='\t',encoding='latin1',na_values=['.','. '])
    p[['Block','Individual','Month','Age','Competition Treatment','# Rosettes','Total Leaf #','Fv/Fm','SPAD','Mortality']].to_csv(D/'plant.csv',index=False)
    f=mouse/'mouse12b.zip'
    assert hashlib.sha256(f.read_bytes()).hexdigest()=='de7e7b5f5d161b58b8b22d1c6b500fda1728f526b10ed2fe204d27e4580d68e8'
    z=zipfile.ZipFile(f)
    m=rdata.read_rda(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('RData')))))['merged_dat']
    m=m[m.age_assess.between(510,690)].sort_values('age_assess').drop_duplicates(['data_type','Mouse.ID'])
    features=['Gait_disorders','Forelimb_grip_strength','Breathing_rate_depth','Body_condition_score']
    print('Mouse landmark',len(m),'with time',m.time2death.ge(0).sum(),'complete',len(m[m.time2death.ge(0)].dropna(subset=features)))
    m=m[m.time2death.ge(0)].dropna(subset=features).copy()
    m['dead']=m.time2death.le(180).astype(int)
    m.groupby(['data_type']+features+['dead'],observed=True).size().rename('n').reset_index().to_csv(D/'mouse_counts.csv',index=False)
if __name__=='__main__':prepare(Path(sys.argv[1]),Path(sys.argv[2]))

