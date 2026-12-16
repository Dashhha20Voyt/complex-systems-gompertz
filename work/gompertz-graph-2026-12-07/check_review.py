import collections,hashlib,json,pathlib,subprocess,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2];O=ROOT/'outputs/gompertz-graph-review-2026-12-07'
S=pathlib.Path('C:/Users/Admin/.agents/skills/scientific-writing/scripts');V=O/'validation';V.mkdir(exist_ok=True)
reports={}
commands={
 'references':['check_references.py',str(O/'source_manifest.json')],
 'claims':['audit_claims.py',str(O/'manuscript.md'),str(O/'claims.csv'),str(O/'source_manifest.json')],
 'consistency':['check_consistency.py',str(O/'consistency_manifest.json')],
 'manifest':['validate_manifest.py',str(O/'manuscript_manifest.json'),'--kind','manuscript']}
for key,args in commands.items():
    q=subprocess.run([sys.executable,str(S/args[0]),*args[1:]],capture_output=True,encoding='utf-8')
    if not q.stdout.strip():raise RuntimeError(q.stderr)
    reports[key]=json.loads(q.stdout);(V/(key+'.json')).write_text(q.stdout,encoding='utf-8')
pending={'CLAIM_NOT_VERIFIED','UNVERIFIED_CLAIM_EVIDENCE','UNVERIFIED_CITATION_MARKER'}
unexpected=[i for r in reports.values() for i in r.get('issues',[]) if i['severity']=='error' and i['code'] not in pending]
from lxml import etree
with zipfile.ZipFile(O/'mortality-structure-literature-review.ru.docx') as z:
    xml=z.read('word/document.xml').decode('utf-8');notes=etree.fromstring(z.read('word/footnotes.xml'))
    assert '[[FN' not in xml
    native_math=xml.count('<m:oMath>');assert native_math==8
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main','r':'http://schemas.openxmlformats.org/package/2006/relationships'}
    assert len(notes.xpath('./w:footnote[@w:id>0]',namespaces=ns))==17
    links=etree.fromstring(z.read('word/_rels/footnotes.xml.rels'))
    targets=[e.get('Target') for e in links]
    assert len(targets)==17 and len(set(targets))==17
    assert all(t.startswith('https://doi.org/10.') for t in targets)

# Independent numerical check of the conditional Gompertz scaling limit.
import math
q=.3;a=.15;b=.4;limitchecks=[]
for n in [20,40,80,160,320]:
    lam=b*(1-q)/(n*q);z0=(1-q)**n;m=round(a/b/z0)
    for t in [0,1,3]:
        z=math.exp(n*math.log1p(-q*math.exp(-lam*t)))
        logS=m*(math.log1p(-z)-math.log1p(-z0));target=-a/b*math.expm1(b*t)
        error=abs(logS-target);limitchecks.append(dict(n=n,t=t,log_survival_error=error))
        if n==320:assert error<.015,error
(V/'gompertz-limit.json').write_text(json.dumps(limitchecks,indent=2),encoding='utf-8')
summary={'unexpected_errors':unexpected,'native_equations':native_math,'native_citations':17,
 'links_match':True,'enumerated_architectures':3,'gompertz_scaling_limit_checked':True,
 'human_verification':'pending','new_Lean_formalization':False,'publication_ready':False,
 'issue_codes':{k:dict(collections.Counter(i['code'] for i in v.get('issues',[]))) for k,v in reports.items()},
 'docx_sha256':hashlib.sha256((O/'mortality-structure-literature-review.ru.docx').read_bytes()).hexdigest()}
(V/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False));assert not unexpected,unexpected
