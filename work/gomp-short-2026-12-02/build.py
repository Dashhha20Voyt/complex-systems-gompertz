import ast,csv,hashlib,json,pathlib,re,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'work/gompertz-docx-deps'))
sys.stdout.reconfigure(encoding='utf-8')
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml
from content import pages
OUT=ROOT/'outputs/gompertz-technical-report-2026-12-02';OUT.mkdir(parents=True,exist_ok=True)
DOCX=OUT/'gompertz-technical-report.ru.docx'
source=pathlib.Path('C:/Users/Admin/Desktop/общее/word/gomp_rep.docx')
source_sha=hashlib.sha256(source.read_bytes()).hexdigest()
assert source_sha=='443097ba2881ee83553b5d666d1e2c0b9763c4d12fdd2c9607f8910213c91dbb'
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
doc=Document();sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=Inches(.65);sec.bottom_margin=Inches(.65)
sec.left_margin=Inches(.75);sec.right_margin=Inches(.75)
sec.footer_distance=Inches(.25)
for name,size in [('Normal',11),('Title',20),('Heading 1',15),('Heading 2',11.5)]:
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor(0,0,0)
    st.paragraph_format.line_spacing=1.05;st.paragraph_format.space_after=Pt(5)
    rf=st.element.get_or_add_rPr().get_or_add_rFonts();rf.set(qn('w:asciiTheme'),'');rf.set(qn('w:hAnsiTheme'),'')
    for node in list(st.element.xpath('.//w:pBdr')):node.getparent().remove(node)
for name in ['Title','Heading 1','Heading 2']:
    doc.styles[name].paragraph_format.keep_with_next=True
doc.styles['Heading 2'].paragraph_format.space_before=Pt(7)
doc.styles['Title'].paragraph_format.space_after=Pt(7)
doc.styles['Heading 1'].paragraph_format.space_after=Pt(8)
helpers=ast.parse((ROOT/'work/build_checked_docx.py').read_text(encoding='utf-8'))
nodes=[n for n in helpers.body if isinstance(n,ast.FunctionDef) and n.name in ['add_math','body','link']]
exec(compile(ast.Module(body=nodes,type_ignores=[]),'tested_native_math_helpers','exec'),globals())
equations=[]
_add_math=add_math
def add_math(para,tex,size=11):
    equations.append(tex)
    tex=tex.replace(r'^{\prime}',"'")
    tex=tex.replace(r'\mathcal H',r'\mathcal{H}')
    return _add_math(para,tex,size)

claims=[];md=[];cid=0
for i,pg in enumerate(pages):
    heading=doc.add_paragraph(pg['title'],style='Title' if i==0 else 'Heading 1')
    heading.paragraph_format.page_break_before=i>0
    md.extend(['# '+pg['title'],''])
    for b in pg['blocks']:
        kind=b['kind'];t=b['text']
        if kind=='sub':
            doc.add_paragraph(t,style='Heading 2');md.extend(['## '+t,'']);continue
        if kind=='eq':
            para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER
            para.paragraph_format.space_before=Pt(2);para.paragraph_format.space_after=Pt(5)
            para.paragraph_format.keep_together=True;add_math(para,t,11)
            line='$$'+t+'$$'
        elif kind=='ref':
            para=body(t,10);para.paragraph_format.line_spacing=1.03;para.paragraph_format.space_after=Pt(8)
            if b.get('doi'):para.add_run(' ');link(para,b['doi'],'https://doi.org/'+b['doi'])
            line=t+(' https://doi.org/'+b['doi'] if b.get('doi') else '')
        else:
            para=body(t,9.5 if kind=='small' else 11)
            line=t
        cid+=1;name=f'C{cid:03d}';eid=b.get('evidence','E001')
        normalized=' '.join(line.split())
        claims.append({'claim_id':name,'section':pg['title'],'claim_kind':'method' if kind=='small' else ('result' if kind=='eq' else 'factual'),'claim_text_sha256':hashlib.sha256(normalized.encode()).hexdigest(),'evidence_ids':eid,'verification_status':'unverified','uncertainty':'human_verification_pending','analysis_intent':'not_applicable'})
        md.extend([line+f' [claim:{name}] [evidence:{eid}]',''])

foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
run=foot.add_run('Рабочая редакция  ·  ');run.font.size=Pt(8)
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');foot._p.append(field)
doc.core_properties.title=pages[0]['title'];doc.core_properties.author=''
doc.core_properties.subject='Достаточные условия гомперцевского риска и границы FPT модели'
doc.save(DOCX)
(OUT/'report-content.json').write_text(json.dumps(pages,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'manuscript.md').write_text('\n'.join(md),encoding='utf-8')
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(claims[0]));w.writeheader();w.writerows(claims)
(OUT/'equations.json').write_text(json.dumps(equations,ensure_ascii=False,indent=2),encoding='utf-8')
sources=[
 ('E001','report','gomp_rep.docx',[],None,'','Local paragraphs 0–80; input SHA256 recorded separately','restricted',''),
 ('E002','journal_article','The Gompertz Law emerges naturally from the inter-dependencies between sub-components in complex organisms',['P. Y. Nielsen','M. K. Jensen','N. Mitarai','S. Bhatt'],2024,'10.1038/s41598-024-51669-5','Assumption 4; equations 5–8; mean field mortality section','public','https://pmc.ncbi.nlm.nih.gov/articles/PMC10786855/'),
 ('E003','journal_article','Exponential increase in mortality with age is a generic property of a simple model system of damage accumulation and death',['A. Ledberg'],2020,'10.1371/journal.pone.0233384','Equation 3; section Basic model properties; threshold definition','public','https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0233384'),
 ('E004','journal_article','Aging in complex interdependency networks',['D. C. Vural','G. Morrison','L. Mahadevan'],2014,'10.1103/PhysRevE.89.022811','Abstract; section II network structures and aging dynamics','public','https://softmath.seas.harvard.edu/wp-content/uploads/2019/10/2014-07.pdf'),
 ('E005','journal_article','Extreme first-passage times for random walks on networks',['S. D. Lawley'],2020,'10.1103/PhysRevE.102.062118','Proposition 1; Theorem 4; arXiv PDF pages 7–8','public','https://arxiv.org/pdf/2008.04496'),
 ('E006','journal_article','Unobserved population heterogeneity: A review of formal relationships',['J. W. Vaupel','T. I. Missov'],2014,'10.4054/DemRes.2014.31.22','Sections 5B 5C and 6; equations 32 36 40; journal pages 670 671 674 675','public','https://www.demographic-research.org/volumes/vol31/22/31-22.pdf'),
 ('E007','preprint','Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents',['T. Kassis','V. Agarwal','Y. He','D. Patel','A. M. Brueckner'],2026,'10.48550/arXiv.2609.00065','Current arXiv bibliographic record; procedural use only','public','https://arxiv.org/abs/2609.00065'),
 ('E008','webpage','Wikipedia Signs of AI writing',[],None,'','Introduction; Caveats; Content; Citations; editorial context only','public','https://en.wikipedia.org/wiki/Wikipedia:Signs_of_AI_writing'),
 ('E009','webpage','Artificial intelligence content detection',[],None,'','Accuracy issues; Text detection; editorial context only','public','https://en.wikipedia.org/wiki/Artificial_intelligence_content_detection'),
 ('E010','software','Local symbolic verification of the technical report',[],2026,'','symbolic-checks.json; corrected Dulac divergence and thirteen other identity checks; generated locally','restricted','')]
manifest={'schema_version':'1.0','sources':[]}
for eid,typ,title,authors,year,doi,loc,conf,url in sources:
    manifest['sources'].append({'evidence_id':eid,'source_type':typ,'title':title,'authors':authors,'year':year,'identifiers':{'doi':doi,'pmid':'','pmcid':'','isbn':'','url':url},'locator':loc,'confidentiality':conf,'verification':{'status':'unverified','source_opened':True,'verified_by':'','verified_on':''}})
(OUT/'source_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'agent-review.json').write_text(json.dumps({'date':'2026-12-02','reviewer':'Codex automated assistant','human_verified':False,'public_sources_opened':[x[0] for x in sources if x[7]=='public'],'source_document_processing':'local only; no upload to detector or web service','excluded_source':'arXiv 2008.10644 was opened during discovery and found unrelated; not cited','scope':'Analytical condensation; no new empirical data; Lean not rerun; submission approval pending'},ensure_ascii=False,indent=2),encoding='utf-8')
review={'completed':False,'verified_by':'','verified_on':''}
manuscript={'schema_version':'1.0','document_id':'gompertz-technical-2026-12-02','study_design':'mathematical_technical_report','draft_status':'draft','submission_ready':False,'registries':{'source_manifest':'source_manifest.json','claim_evidence':'claims.csv','consistency_manifest':'consistency_manifest.json','authorship_manifest':'authorship.json','reporting_coverage':'reporting_coverage.json'},'reporting_guidelines':[],'human_verification':review,'confidentiality_review':dict(review,external_services_authorized=False,policy_checked=False),'required_statements':{x:('draft' if x in ['ai_disclosure','code_availability','data_availability'] else 'not_applicable' if x in ['ethics','consent','registration'] else 'missing') for x in ['ai_disclosure','author_contributions','code_availability','conflicts','consent','data_availability','ethics','funding']}}
(OUT/'manuscript_manifest.json').write_text(json.dumps(manuscript,ensure_ascii=False,indent=2),encoding='utf-8')
with zipfile.ZipFile(DOCX) as z:
    assert z.testzip() is None
    xml=etree.fromstring(z.read('word/document.xml'));nmath=len(xml.findall('.//{'+MATH_NS+'}oMath'))
    assert nmath==len(equations)
assert hashlib.sha256(source.read_bytes()).hexdigest()==source_sha
quality={'input':str(source),'input_sha256':source_sha,'output':str(DOCX),'output_sha256':hashlib.sha256(DOCX.read_bytes()).hexdigest(),'native_equations':nmath,'planned_pages':len(pages),'external_scientific_references':5,'procedural_references':1,'human_verification':'pending','visual_qa':'pending'}
(OUT/'quality-check.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(quality,ensure_ascii=False,indent=2))
