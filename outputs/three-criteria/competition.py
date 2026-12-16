"""Post hoc tree sensitivity. Treat baseline suppression as environment only."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import predict, evaluate
from prepare import forest,finish,WORK,OUT

if __name__=='__main__':
    dest=OUT/'competition'
    dest.mkdir(exist_ok=True)
    work=WORK/'competition'
    work.mkdir(exist_ok=True)
    g=pd.concat([forest(st) for st in ('OR','WA')],ignore_index=True)
    shade=(g.z.astype(int)//2)%2
    g['env']+='/shade'+shade.astype(str)
    g['strict']+='/shade'+shade.astype(str)
    for col in ['z','end']:
        start=g[col].copy()
        v=start.fillna(0).astype(int)
        g[col]=(v%2+2*(v//4)).where(start.notna())
    g=finish(g,2)
    g.loc[~g.a,['row','y']].to_csv(work/'outcomes.csv',index=False)
    f=g.drop(columns='y')
    f.loc[~f.a,['z','end']]=np.nan
    f.to_csv(work/'features.csv',index=False)
    predict.WORK=evaluate.WORK=work
    predict.OUT=evaluate.OUT=dest
    predict.main()
    evaluate.main()
