import collections,hashlib,json,pathlib,re,subprocess,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/gompertz-synthesis-2026-12-02'
S=pathlib.Path('C:/Users/Admin/.agents/skills/scientific-writing/scripts')
V=OUT/'report-validation';V.mkdir(exist_ok=True)
facts={'schema_version':'1.0','methods':[],'results':[],
    'numeric_facts':[{'fact_id':'N001','concept':'Lean theorem count','section':'Воспроизводимость',
      'value':218,'unit':'theorems','numerator':None,'denominator':None,'sample_size':None,
      'analysis_set':'full Lean package','evidence_ids':['E002']}]}
(OUT/'consistency_manifest.json').write_text(json.dumps(facts,ensure_ascii=False,indent=2),encoding='utf-8')
reports={}
commands={
 'references':['check_references.py',str(OUT/'source_manifest.json')],
 'claims':['audit_claims.py',str(OUT/'manuscript.md'),str(OUT/'claims.csv'),str(OUT/'source_manifest.json')],
 'consistency':['check_consistency.py',str(OUT/'consistency_manifest.json')],
 'manifest':['validate_manifest.py',str(OUT/'manuscript_manifest.json'),'--kind','manuscript']}
for key,args in commands.items():
    q=subprocess.run([sys.executable,str(S/args[0]),*args[1:]],capture_output=True,encoding='utf-8')
    report=json.loads(q.stdout);reports[key]=report
    (V/(key+'.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
pending={'CLAIM_NOT_VERIFIED','UNVERIFIED_CLAIM_EVIDENCE','UNVERIFIED_CITATION_MARKER'}
unexpected=[i for r in reports.values() for i in r.get('issues',[])
            if i['severity']=='error' and i['code'] not in pending]
with zipfile.ZipFile(OUT/'gompertz-short-technical-report.ru.docx') as z:
    xml=z.read('word/document.xml').decode('utf-8')
    math_count=xml.count('<m:oMath>')
    assert math_count>=8,math_count
manifest=json.loads((ROOT/'outputs/gompertz-local-stability-2026-12-02/project/manifest.json').read_text(encoding='utf-8'))
assert manifest['theorem_count']==facts['numeric_facts'][0]['value']
summary={'unexpected_errors':unexpected,'native_equations':math_count,
  'theorem_count_consistent':True,'human_verification':'pending',
  'publication_gate':'not_passed_pending_accountable_human',
  'issue_codes':{k:dict(collections.Counter(i['code'] for i in v.get('issues',[])))
                 for k,v in reports.items()},
  'docx_sha256':hashlib.sha256((OUT/'gompertz-short-technical-report.ru.docx').read_bytes()).hexdigest()}
(V/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False))
assert not unexpected,unexpected

