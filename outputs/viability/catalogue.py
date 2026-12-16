"""Build the offline search snapshot from the accompanying CSV exports."""
from pathlib import Path
import csv,re,html,json,collections,unicodedata,urllib.parse,zipfile
from search import save
D=Path(__file__).resolve().parent
def read(n):
    with (D/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def lines(n):return (D/n).read_text(encoding='utf8').splitlines()
def clean(s):return ' '.join(html.unescape(re.sub('<[^>]*>','',s or '')).split())
def norm(s):return re.sub(r'[\W_]+','',unicodedata.normalize('NFKC',clean(s)).casefold())
def doi(s):return re.sub('^https?://(dx[.])?doi[.]org/','',s.strip().lower())
def url(d,i):
    if d.startswith('10.'):return 'https://doi.org/'+urllib.parse.quote(d,safe='/():;.-_')
    if i.startswith(('https://','http://')):return i
    if re.match(r'^[A-Z]+:[\w.-]+$',i):return 'https://europepmc.org/article/'+i.replace(':','/')
    return ''
def joined(xs):return ' · '.join(sorted(set(x for x in xs if x)))
ref={}
seedfiles='references more focused follow complexity finch metrics'.split()
for n in seedfiles:
    for r in read(n):
        if r['title']:ref[r['key']]=r
for s in lines('manual.txt'):
    k,d,y,a,t,j=s.split('|')
    ref[k]=dict(key=k,doi=d,year=y,authors_first_three=a,title=t,record='web '+j,type='article')
notes={}
for n in ['central.txt','notes.txt','theory.txt','extensions.txt']:
    for s in lines(n):
        if not s:continue
        if s.startswith('# '):group=s[2:];continue
        k,kind,body=s.split('|')
        assert k in ref and k not in notes,k
        notes[k]=(group,kind,body)
for k,r in ref.items():
    r['title']=clean(r['title'])
    if k=='rip':r['title']='The capacity of storage-reservoirs for water-supply'
    if k=='generator':r['type']='preprint'
    if k=='correction':r['type']='correction'
    assert r['doi'].lower().startswith('10.') and r['title'],k
save('reading','key topic evidence year authors_preview title doi url type note',[
    [k,g,e,r['year'],r['authors_first_three'],r['title'],r['doi'],url(r['doi'],''),r['type'],b] for k,(g,e,b) in notes.items() for r in [ref[k]]])
save('anchors','key year authors_preview title doi url type metadata_source',[[k,r['year'],r['authors_first_three'],r['title'],r['doi'],url(r['doi'],''),r['type'],r['record']] for k,r in ref.items()])
(D/'reading.bib').write_text('\n\n'.join('@misc{'+k+',\n  title = {{'+r['title'].replace('&',r'\&')+'}},\n  year = {'+r['year']+'},\n  doi = {'+r['doi']+'},\n  url = {'+url(r['doi'],'')+'}\n}' for k in notes for r in [ref[k]]),encoding='utf8')
sources='records expanded retry horizons chains extra_refs forward recovered next focus_cites follow_cites complex_cites finch_cites finch_refs metric_cites'.split()
extra='metadata enrich bridges priority finch_meta metric_meta'.split()
raw=[];named=collections.defaultdict(set)
for k,r in ref.items():raw.append(('anchor',k,r['title'],doi(r['doi']),r['year'],'','anchor'))
counts={}
for f in sources+extra:
    data=read(f);counts[f]=len(data)
    for r in data:raw.append((r['database'],r['tag'],clean(r['title']),doi(r['doi']),r['year'],r['id'],f))
for db,tag,t,d,y,i,f in raw:
    if t and d:named[norm(t)].add(d)
records={}
for db,tag,t,d,y,i,f in raw:
    titlekey=norm(t)
    candidates=named.get(titlekey,())
    if not d and len(titlekey)>=24 and len(candidates)==1:d=next(iter(candidates))
    key='doi:'+d if d else ('title:'+titlekey if titlekey else 'id:'+i)
    if not (d or titlekey or i):continue
    if f in extra and key not in records:continue
    v=records.setdefault(key,dict(title='',year='',doi=d,url='',anchor='',databases=set(),paths=set(),citing=set(),source=set()))
    if not v['title'] and t:v['title']=t
    if not v['year'] and re.fullmatch(r'\d{4}',y):v['year']=y
    if not v['url']:v['url']=url(d,i)
    if db=='anchor':v['anchor']=tag
    if f not in extra:
        v['databases'].add(db);v['paths'].add(tag);v['source'].add(f)
        if db in ['OpenCitations','EuropePMCForward']:v['citing'].add(tag)
        if f=='chains' and tag.endswith('_cites'):v['citing'].add(tag[:-6])
allrows=[]
for v in records.values():
    k=v['anchor'];g,e,b=notes.get(k,('','',''))
    allrows.append([k,g,e,v['year'],ref.get(k,{}).get('authors_first_three',''),v['title'],v['doi'],v['url'],b,joined(v['databases']),joined(v['paths']),len(v['citing']),joined(v['citing']),joined(v['source'])])
allrows.sort(key=lambda a:(not bool(a[8]),not bool(a[0]),not bool(a[5]),-a[11],a[5].lower()))
save('catalogue','key topic evidence year authors_preview title doi url note databases tags cites_n cites_keys files',allrows)
save('finch_followup','year title doi url note',[[r[3],r[5],r[6],r[7],r[8]] for r in allrows if 'finch' in r[12].split(' · ')])
log=[]
for f in sources+extra:
    a=read(('search' if f=='records' else f)+'_log')
    log.append([f,len(a),sum(bool(x['errors']) for x in a),sum(int(x['retrieved'])==0 for x in a),counts[f]])
save('coverage','file calls with_error empty_returns rows',log)
web=[json.loads(s) for s in lines('web.jsonl') if s.strip()]
queries=sum(len(r['input']) if isinstance(r['input'],list) else len(r['input'].get('literature_search_query',[])) for r in web if r['kind'] in ['search','literature'])
stats=dict(rows=sum(counts[f] for f in sources),anchors=len(ref),notes=len(notes),catalogue=len(allrows),named=sum(bool(a[5]) for a in allrows),doi=sum(bool(a[6]) for a in allrows),web_queries=queries,web_batches=len(web),web_access_issues=sum(r.get('status')=='access issue' for r in web),topics=len({x['tag'] for f in ['expanded_log','horizons_log'] for x in read(f)}),citing_multiple=sum(a[11]>=2 for a in allrows))
assert sum(bool(a[8]) for a in allrows)==len(notes)
(D/'stats.json').write_text(json.dumps(stats,indent=2),encoding='utf8')
print(stats)
template=(D/'template.html').read_text(encoding='utf8')
def link(k):
    r=ref[k];return '<a href="'+html.escape(url(r['doi'],''))+'">'+html.escape(r['authors_first_three'].split(',')[0])+' ('+r['year']+')</a>'
template=re.sub(r'\[\[([a-z0-9]+)\]\]',lambda m:link(m[1]),template)
for k,n in stats.items():template=template.replace('%%'+k+'%%',f'{n:,}'.replace(',',' '))
template=template.replace('%%DATA%%',json.dumps(allrows,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c'))
assert '%%' not in template
(D/'literature.html').write_text(template,encoding='utf8')
with zipfile.ZipFile(D/'search.zip','w',zipfile.ZIP_DEFLATED,compresslevel=7) as z:
    for p in sorted(D.iterdir()):
        if p.suffix in ['.py','.csv','.txt','.html','.jsonl','.bib','.json'] and p.name not in ['layout.py','additional.txt','unique.csv','web_queries.json']:
            z.write(p,p.name)
