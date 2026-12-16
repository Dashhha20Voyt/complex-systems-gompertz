"""Within-model check of information lost by retaining only current mortality.
All stages of the selected matrices are eligible, including nonreproductive stages.
No rounding is used in the survival recursion.
"""
from pathlib import Path
import hashlib, json, sys, warnings
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent

def load(folder,kind):
    file = folder/(kind+'.RData')
    meta = json.loads((ROOT/'sources.json').read_text())
    assert hashlib.sha256(file.read_bytes()).hexdigest()==meta[file.name][1]
    if '--trusted-cache' in sys.argv:
        import pickle
        with (folder/(kind+'.pkl')).open('rb') as f:
            return pickle.load(f)
    import rdata
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return next(iter(rdata.read_rda(file).values()))

def evaluate(U,classes,info):
    U = U/np.maximum(U.sum(axis=0),1)
    P = U.T
    n = len(P)
    S = [np.ones(n)]
    for _ in range(max(n-1,10)):
        S.append(P@S[-1])
    S = np.array(S)
    q = 1-S[1]
    follow = np.divide(S[2],S[1],out=np.zeros(n),where=S[1]>0)
    change = 1-follow-q
    active = classes.MatrixClassOrganized.to_numpy()=='active'
    pairs = np.triu_indices(n,1)
    i,j = pairs
    keep = active[i]&active[j]&(S[1,i]>1e-12)&(S[1,j]>1e-12)
    i,j = i[keep],j[keep]
    gap = abs(q[i]-q[j])
    opposite = (np.minimum(change[i],change[j])<-.01)&(np.maximum(change[i],change[j])>.01)
    row = dict(info,states=n,pairs=len(i))
    examples = []
    for key,limit in [('equal',1e-12),('near',.01+1e-12)]:
        use = gap<=limit
        row[key+'_pairs'] = int(use.sum())
        row[key+'_opposite'] = int((use&opposite).sum())
        row[key+'_different'] = 0
        row[key+'_5gap'] = 0.
        row[key+'_10gap'] = 0.
        if not use.any():
            continue
        a,b = i[use],j[use]
        maxgap = np.abs(S[:n,a]-S[:n,b]).max(axis=0)
        row[key+'_different'] = int((maxgap>1e-9).sum())
        for h in [5,10]:
            row[key+f'_{h}gap'] = 100*abs(S[h,a]-S[h,b]).max()
        for test,mask in [('largest',use),('opposite',use&opposite)]:
            if not mask.any():
                continue
            k = np.argmax(np.where(mask,abs(S[5,i]-S[5,j]),-1.))
            record = dict(info,criterion=key,test=test)
            for letter,l in [('a',i[k]),('b',j[k])]:
                record[letter+'_stage'] = str(classes.MatrixClassAuthor.iloc[l])
                record[letter+'_index'] = int(l)+1
                record[letter+'_q'] = 100*q[l]
                record[letter+'_change'] = 100*change[l]
                record[letter+'_curve'] = json.dumps(S[:11,l].tolist())
                record[letter+'_S5'] = 100*S[5,l]
                # Decompose next-interval shift into actual outgoing edges.
                terms = P[l]*(q-q[l])/S[1,l]
                assert abs(terms.sum()-change[l])<1e-10
                record[letter+'_moves'] = json.dumps([
                    [str(classes.MatrixClassAuthor.iloc[r]),float(P[l,r]/S[1,l]),float(q[r]),float(terms[r])]
                    for r in np.flatnonzero(P[l]>0)],ensure_ascii=False)
            examples.append(record)
    return row,examples

def main(folder):
    selected = pd.read_csv(ROOT/'matrix_selection.csv').set_index('id')
    rows,examples = [],[]
    for kind in ['plant','animal']:
        d = load(folder,kind)
        for i,ident in enumerate(d['metadata'].MatrixID):
            ident = int(ident)
            if ident not in selected.index:
                continue
            info = selected.loc[ident].to_dict()
            if info['db']!=kind:
                continue
            info['id'] = ident
            row,ex = evaluate(np.asarray(d['mat'][i]['matU'],float),d['matrixClass'][i],info)
            rows.append(row)
            examples.extend(ex)
    t = pd.DataFrame(rows)
    assert len(t)==2945 and t.id.is_unique and t.species.nunique()==427
    t.to_csv(ROOT/'matrix_check.csv',index=False)
    pd.DataFrame(examples).to_csv(ROOT/'examples.csv',index=False)
    for k,g in t.groupby('db'):
        for col in ['pairs','equal_pairs','equal_different','equal_opposite','near_pairs','near_opposite']:
            u=g[g[col]>0]
            print(k,col,len(u),u.species.nunique())
        for col in ['equal_5gap','near_5gap','equal_10gap']:
            u=g[g[col]>10+1e-9]
            print(k,col,len(u),u.species.nunique())

if __name__=='__main__':
    main(Path(sys.argv[1]))

