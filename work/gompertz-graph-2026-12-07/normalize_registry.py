import json,pathlib
O=pathlib.Path(__file__).resolve().parents[2]/'outputs/gompertz-graph-review-2026-12-07'
p=O/'source_manifest.json';m=json.loads(p.read_text(encoding='utf-8'))
for s in m['sources']:
    s.pop('access',None);s.pop('citation',None)
    if s['evidence_id']=='E005':s['source_type']='chapter'
    if s['evidence_id']=='E018':s['authors']=[]
p.write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf-8')
(O/'reporting_coverage.json').write_text(json.dumps({'document_type':'narrative_literature_review','applicable_empirical_reporting_guideline':None,'rationale':'Targeted narrative synthesis and mathematical proof sketches; not a systematic review or empirical study.','human_approval':'pending'},indent=2),encoding='utf-8')
