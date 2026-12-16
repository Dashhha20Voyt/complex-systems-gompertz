import json,pathlib,re,sys
sys.stdout.reconfigure(encoding='utf-8')
O=pathlib.Path('work/reserve-search')
rows={};pools={}
for p in sorted(O.glob('*.json')):
    a=json.loads(p.read_text())
    if '.ep.' in p.name:a=a['results']['resultList']['result']
    for x in a:
        title=x.get('title') or ''
        key=re.sub('[^a-z0-9]','',title.lower())
        if not key:continue
        abst=' '.join((x.get('abstract_inverted_index') or {}).keys())
        if key not in rows or abst:rows[key]=(title,x.get('doi'),abst,x.get('publication_year') or x.get('pubYear'))
        pools.setdefault(key,[]).append(p.stem)
print('distinct by title',len(rows))
for i,(k,(t,d,a,y)) in enumerate(rows.items()):
    src=','.join(pools[k])
    if re.search(sys.argv[1],(src+' '+t+' '+a) if len(sys.argv)<3 else src+' '+t,re.I):print(i,y,t,d)
