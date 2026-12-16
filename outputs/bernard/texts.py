from audit import *
import xml.etree.ElementTree as ET
def inspect(d):
    url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+u.urlencode(dict(query='DOI:"'+d+'"',format='json',resultType='core'))
    pmc=state=err=where='';n=0
    try:
        r=next((x for x in fetch(url)['resultList']['result'] if x.get('doi','').lower()==d),None)
        if not r:return [d,'no match','','',0,url,'']
        pmc=r.get('pmcid','');state='metadata'
        if r.get('abstractText'):
            (cache/(d.replace('/','_')+'.abstract')).write_text(plain(r['abstractText']),encoding='utf8')
            state='abstract'
        if pmc:
            url='https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc+'/fullTextXML'
            root=ET.fromstring(fetch(url,'xml'))
            text=lambda x:' '.join(''.join(x.itertext()).split())
            refs=[x for x in root.findall('.//ref') if any(q in text(x).lower() for q in [seed,'testing finch','role of organismal modularity'])]
            ids={x.get('id') for x in refs}
            contexts=[text(x) for x in root.findall('.//body//p') if any(z.get('rid') in ids for z in x.iter('xref')) or 'bernard et al' in text(x).lower()]
            (cache/(d.replace('/','_')+'.contexts')).write_text('\n'.join([text(x) for x in refs]+contexts),encoding='utf8')
            n=len(contexts);where=','.join(str(v) for v in ids);state='XML'
    except Exception as e:err=str(e)[:100]
    return [d,state,pmc,where,n,url,err]
if __name__=='__main__':
    ds=[r['doi'] for r in read('audit')]+['10.1111/2041-210x.14164','10.1111/2041-210x.14335']
    with cf.ThreadPoolExecutor(4) as p:
        save('texts','doi access pmc ref contexts url error',list(p.map(inspect,ds)))
    fields='doi title authors nrefs exact key cited_author cited_title cited_journal cited_year url error'
    save('retry',fields,[check(d) for d in ['10.1016/j.isci.2023.106533','10.1017/9781009007245.009','10.1111/2041-210x.14164','10.1111/2041-210x.14335']])
    url='https://api.openalex.org/works?filter=cites:W2991306124&select=doi,title,id,publication_year&per_page=50'
    try:
        r=fetch(url);save('alex','doi title id year',[[x['doi'],x['title'],x['id'],x['publication_year']] for x in r['results']]);error=''
    except Exception as e:error=str(e)
    save('alex_log','url error',[[url,error]])
