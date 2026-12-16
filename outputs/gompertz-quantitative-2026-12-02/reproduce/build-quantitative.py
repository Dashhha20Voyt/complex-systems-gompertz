"""Build the report, native Word mathematics and non-fabricated verification ledgers."""
import ast,csv,hashlib,importlib.util,json,pathlib,re,sys,zipfile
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

spec=importlib.util.spec_from_file_location('new_content',pathlib.Path(__file__).with_name('quantitative-content.py'))
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);pages=mod.pages
OUT=ROOT/'outputs/gompertz-quantitative-2026-12-02'
DOCX=OUT/'gompertz-quantitative-report.ru.docx'
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
doc=Document();sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=Inches(.65);sec.bottom_margin=Inches(.65)
sec.left_margin=Inches(.75);sec.right_margin=Inches(.75);sec.footer_distance=Inches(.25)
for name,size in [('Normal',11),('Title',20),('Heading 1',15),('Heading 2',11.5)]:
    st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor(0,0,0)
    st.paragraph_format.line_spacing=1.04;st.paragraph_format.space_after=Pt(5)
    rf=st.element.get_or_add_rPr().get_or_add_rFonts()
    rf.set(qn('w:asciiTheme'),'');rf.set(qn('w:hAnsiTheme'),'')
    for node in list(st.element.xpath('.//w:pBdr')):node.getparent().remove(node)
for name in ['Title','Heading 1','Heading 2']:
    doc.styles[name].paragraph_format.keep_with_next=True
doc.styles['Heading 2'].paragraph_format.space_before=Pt(6)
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
    return _add_math(para,tex,size)

claims=[];md=[]
for i,pg in enumerate(pages):
    heading=doc.add_paragraph(pg['title'],style='Title' if i==0 else 'Heading 1')
    heading.paragraph_format.page_break_before=i>0
    md.extend(['# '+pg['title'],''])
    for block in pg['blocks']:
        kind=block['kind'];t=block['text']
        if kind=='sub':
            doc.add_paragraph(t,style='Heading 2');md.extend(['## '+t,'']);continue
        if kind=='eq':
            para=doc.add_paragraph();para.alignment=WD_ALIGN_PARAGRAPH.CENTER
            para.paragraph_format.space_before=Pt(1);para.paragraph_format.space_after=Pt(4)
            para.paragraph_format.keep_together=True;add_math(para,t,11)
            line='$$'+t+'$$'
        else:
            para=body(t,10 if kind in ['small','ref'] else 11)
            if kind=='ref':
                para.paragraph_format.space_after=Pt(11)
                para.add_run(' ');link(para,'Источник',block['url'])
            line=t+(' '+block['url'] if kind=='ref' else '')
        cid=f'C{len(claims)+1:03d}';eid=block.get('evidence','E001')
        claims.append(dict(claim_id=cid,section=pg['title'],claim_kind='result' if kind=='eq' else 'factual',
            claim_text_sha256=hashlib.sha256(' '.join(line.split()).encode()).hexdigest(),
            evidence_ids=eid.replace(',',';'),verification_status='unverified',uncertainty='not_applicable',
            analysis_intent='not_applicable'))
        md.extend([line+f' [claim:{cid}] [evidence:{eid}]',''])
foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
rr=foot.add_run('Рабочая редакция  ·  ');rr.font.size=Pt(8)
field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');foot._p.append(field)
doc.core_properties.title=pages[0]['title'];doc.core_properties.author=''
doc.core_properties.subject='Количественные условия закона Гомпертца и критические режимы ремонта'
doc.save(DOCX)
(OUT/'report-content.json').write_text(json.dumps(pages,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'manuscript.md').write_text('\n'.join(md),encoding='utf-8')
(OUT/'equations.json').write_text(json.dumps(equations,ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'claims.csv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(claims[0]));writer.writeheader();writer.writerows(claims)

records=[
 ('E001','report','Local analytical derivations in the present report',[],2026,'','',
  'Theorems 1–4, critical tracking lemma, explicit assumptions and proofs; generated locally'),
 ('E002','software','Lean quantitative proof and compiler axiom audit',[],2026,'','',
  'formal/GompertzQuantitative.lean; formal/verification.json; all 16 declarations; Lean 4.24.0'),
 ('E003','software','Exact local symbolic and rational verification',[],2026,'','',
  'mathematical-checks.json; window-certificate.json; 25 SymPy identities, exact rational interval certificate'),
 ('E004','journal_article','A justification of some common laws of mortality',['D. R. Brillinger'],1961,'',
  'https://www.stat.berkeley.edu/~brill/Papers/mortality.pdf','Full scanned paper pp.116–119; Theorems I–III'),
 ('E005','journal_article','Extreme first-passage times for random walks on networks',['S. D. Lawley'],2020,
  '10.1103/PhysRevE.102.062118','https://arxiv.org/pdf/2008.04496','Proposition 1; Theorem 4; full author preprint'),
 ('E006','journal_article','Application of the first exit time stochastic model with self-repair mechanism to human mortality rates',
  ['N. Shimoyama','M. Hosonuma'],2024,'10.1007/s00285-024-02150-4',
  'https://link.springer.com/article/10.1007/s00285-024-02150-4','Publisher full text sections 3.2–3.4 and discussion'),
 ('E007','journal_article','A unifying theory of aging and mortality',
  ['V. Flietner','B. Heidergott','F. den Hollander','I. Lindner','A. Parvaneh','H. Strulik'],2025,
  '10.1038/s41598-025-11454-4','https://www.nature.com/articles/s41598-025-11454-4',
  'Mean-field and homogeneity assumptions; sentence that error bounds remain a challenge; Theorem 8'),
 ('E008','journal_article','A Nonequilibrium Internal-Time Model of Aging: Entropy-Normalized Biological Proper Time and Repair Bifurcations',
  ['M. A. Taye'],2026,'10.29322/IJSRP.16.06.2026.p17424',
  'https://www.ijsrp.org/research-paper-0626/ijsrp-p17424.pdf',
  'Publisher PDF p.1 abstract and saturating-repair section; only scalar equation and fold threshold compared'),
 ('E009','journal_article','A damage accumulation model identifies distinct aging regimes across species',
  ['N. Raz','Y. Yang','G. Pridham','B. Shenhar','S. Frenkel','T. Levy','T. Tlusty','A. Mayo','U. Alon'],2026,
  '10.1038/s43587-026-01138-7','https://pmc.ncbi.nlm.nih.gov/articles/PMC13278975/',
  'Full model equation, threshold first-passage definition, ballistic and quasi-steady regimes'),
 ('E010','preprint','Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents',
  ['T. Kassis','V. Agarwal','Y. He','D. Patel','A. M. Brueckner'],2026,'10.48550/arXiv.2609.00065',
  'https://arxiv.org/abs/2609.00065','Current arXiv metadata opened 2026-12-02; procedural use only')]
sources=[]
for eid,typ,title,authors,year,doi,url,loc in records:
    sources.append(dict(evidence_id=eid,source_type=typ,title=title,authors=authors,year=year,
        identifiers=dict(doi=doi,pmid='',pmcid='',isbn='',url=url),locator=loc,
        confidentiality='public' if url else 'restricted',
        verification=dict(status='unverified',source_opened=True,verified_by='',verified_on='')))
(OUT/'source_manifest.json').write_text(json.dumps(dict(schema_version='1.0',sources=sources),ensure_ascii=False,indent=2),encoding='utf-8')
review=dict(completed=False,verified_by='',verified_on='')
manifest=dict(schema_version='1.0',document_id='gompertz-quantitative-2026-12-02',study_design='mathematical_technical_report',
    draft_status='draft',submission_ready=False,
    registries=dict(source_manifest='source_manifest.json',claim_evidence='claims.csv',
        consistency_manifest='consistency_manifest.json',authorship_manifest='authorship.json',reporting_coverage='reporting_coverage.json'),
    reporting_guidelines=[],human_verification=review,
    confidentiality_review=dict(review,external_services_authorized=False,policy_checked=False),
    required_statements={x:('draft' if x in ['ai_disclosure','code_availability','data_availability'] else
        'not_applicable' if x in ['ethics','consent','registration'] else 'missing') for x in
        ['ai_disclosure','author_contributions','code_availability','conflicts','consent','data_availability','ethics','funding']})
(OUT/'manuscript_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'consistency_manifest.json').write_text(json.dumps(dict(schema_version='1.0',methods=[],numeric_facts=[],results=[]),indent=2),encoding='utf-8')
(OUT/'authorship.json').write_text(json.dumps(dict(status='unresolved',authors=[],accountable_human=None,
    ai_used=True,ai_purpose='Local mathematical derivation, Lean proofs, checks and report preparation; not an author'),indent=2),encoding='utf-8')
(OUT/'reporting_coverage.json').write_text(json.dumps(dict(document_type='mathematical_technical_report',
    applicable_empirical_reporting_guideline=None,rationale='Mathematical models and synthetic consistency checks; no empirical study or systematic review.',human_approval='pending'),indent=2),encoding='utf-8')
with zipfile.ZipFile(DOCX) as z:
    assert z.testzip() is None
    xml=etree.fromstring(z.read('word/document.xml'))
    nmath=len(xml.findall('.//{'+MATH_NS+'}oMath'))
    assert nmath==len(equations)
quality=dict(output=str(DOCX),output_sha256=hashlib.sha256(DOCX.read_bytes()).hexdigest(),
    native_equations=nmath,planned_pages=len(pages),claims=len(claims),human_verification='pending',visual_qa='pending')
(OUT/'quality-check.json').write_text(json.dumps(quality,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(quality,ensure_ascii=False,indent=2))
