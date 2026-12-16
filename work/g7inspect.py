import pickle
for n in ['plant','animal']:
 d=pickle.load(open('work/g7src/'+n+'.pkl','rb'));m=d['metadata'];print(n,','.join(m.columns));print(str(d['matrixClass'][0])[:450],str(d['mat'][0])[:400]);print(str(d['version'])[:450])
 m.to_csv('work/g7src/'+n+'m.csv',index=False)
 for c in m:
  if m[c].nunique()<18:print(c,m[c].value_counts().head(6).to_dict().__str__()[:180])

