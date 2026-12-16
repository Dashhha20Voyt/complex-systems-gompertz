from audit import *
import xml.etree.ElementTree as ET
def getsource(pair):
    k,url=pair;out='';err=''
    try:
        raw=fetch(url,'bytes',35)
        if raw.startswith(b'%PDF'):
            (cache/(k+'.pdf')).write_bytes(raw);out='PDF'
        elif 'BioC' in url:
            doc=json.loads(raw)[0]['documents'][0]
            para=[x['text'] for x in doc['passages'] if 'text' in x]
            (cache/(k+'.txt')).write_text('\n'.join(para),encoding='utf8')
            out='BioC '+str(len(para))
        else:
            body=raw.decode('utf8','replace')
            (cache/(k+'.html')).write_text(body,encoding='utf8')
            out=plain(body)[:70]
    except Exception as e:err=str(e)[:110]
    return [k,url,out,err]
if __name__=='__main__':
    items={'thesis':'https://ora.ox.ac.uk/objects/uuid:8936a6b3-3fcd-4917-92cc-a3aa37684642/files/dt435gd53v',
    'oxford':'https://ora.ox.ac.uk/objects/uuid:82d2361a-7a0f-4b15-8e62-e89ffb0ddc7b',
    'oldforest':'https://www.nature.com/articles/s43247-025-02889-8',
    'proteomics':'https://ma.dbio.uevora.pt/PPTs/Proteomics_Non-model.pdf',
    'openaire':'https://api.openaire.eu/graph/v1/researchProducts/doi_________::'+hashlib.md5(seed.encode()).hexdigest()}
    for pmc in set([r['pmc'] for r in read('texts') if r['pmc']]+['PMC8727146','PMC9170523','PMC7938170']):
        items[pmc]='https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/'+pmc+'/unicode'
    with cf.ThreadPoolExecutor(4) as p:save('extra','item url access error',list(p.map(getsource,items.items())))
