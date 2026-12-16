"""Post-forecast environmental audit using the tank chosen in authors' Bucket_Environment.R."""
from calendar import month_name
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import requests

OUT = Path(__file__).resolve().parent
raw = OUT.parents[1]/'work/second-coral/ParametersRExperiment.csv'
if not raw.exists():
    raw.parent.mkdir(parents=True,exist_ok=True)
    r=requests.get('https://ndownloader.figshare.com/files/58115797',timeout=40)
    r.raise_for_status()
    raw.write_bytes(r.content)
assert hashlib.md5(raw.read_bytes()).hexdigest()=='7c682562d50145bfc6e57b87ba9051d0'
w=pd.read_csv(raw)
w=w[w.Tank.eq('3c')].copy()


def parse_date(row):
    if pd.isna(row.Date) or pd.isna(row.Month):
        return pd.NaT
    try:
        p,q,year=map(int,row.Date.split('/'))
        mon=list(month_name).index(row.Month.strip())
        day=q if p==mon else p if q==mon else None
        return pd.Timestamp(year=year,month=mon,day=day) if day else pd.NaT
    except (ValueError,TypeError):
        return pd.NaT


w['date']=w.apply(parse_date,axis=1)
for col in ['Salinity','Temp']:
    w[col]=pd.to_numeric(w[col],errors='coerce')
# Equal-day weights. Count missing dates and non-numeric entries by reporting coverage.
daily=w.dropna(subset=['date']).groupby('date')[['Salinity','Temp']].mean()
rows=[]
for age,dt in [(50,'2024-06-17'),(117,'2024-08-23')]:
    t=pd.Timestamp(dt)
    k=daily[(daily.index>=t)&(daily.index<t+pd.Timedelta(days=28))]
    for col in k:
        v=k[col].dropna()
        rows.append(dict(age=age,tank='3c',variable=col,valid_days=len(v),mean=v.mean(),minimum=v.min(),maximum=v.max()))
env=pd.DataFrame(rows)
env.to_csv(OUT/'environment.csv',index=False)
print(env.round(3).to_string(index=False))
