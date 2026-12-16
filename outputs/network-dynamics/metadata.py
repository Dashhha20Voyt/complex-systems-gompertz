from pathlib import Path
import urllib.request as u,urllib.parse as p,json,csv,concurrent.futures as cf,sys
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1])
cache.mkdir(exist_ok=True,parents=True)
def get(url):
    with u.urlopen(u.Request(url,headers={'User-Agent':'ComparativeDemographyReview/1.0'}),timeout=45) as f:return json.load(f)
def work(row):
    k,doi=row.split()
    f=cache/(k+'.json')
    try:
        if f.exists():r=json.loads(f.read_text(encoding='utf8'))
        else:
            r=get('https://api.openalex.org/works/https://doi.org/'+p.quote(doi,safe='/'))
            f.write_text(json.dumps(r),encoding='utf8')
        assert r['doi'].lower().endswith(doi.lower())
        return [k,doi,r['publication_year'],', '.join(a['author']['display_name'] for a in r['authorships'][:3]),r['title'],r['id']]
    except Exception as e:
        try:
            r=get('https://api.crossref.org/works/'+p.quote(doi,safe='/'))['message']
            return [k,doi,r['issued']['date-parts'][0][0],', '.join(a['family'] for a in r['author'][:3]),r['title'][0],r['URL']]
        except Exception as err:return [k,doi,'','','',str(e)+' '+str(err)]
with cf.ThreadPoolExecutor(4) as pool:
    rows=list(pool.map(work,(D/'ids.txt').read_text().splitlines()))
with (D/'references.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['key','doi','year','first_authors_up_to_three','title','record']);w.writerows(rows)
for r in rows:print(r[0],r[2],r[4][:67],r[5] if not r[4] else '')

