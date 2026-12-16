"""Build a pedagogical expansion while preserving the previously delivered report."""
import ast,hashlib,json,pathlib,re,sys,zipfile,datetime
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'work'/'gompertz-docx-deps'))
sys.stdout.reconfigure(encoding='utf-8')
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH,WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree
import latex2mathml.converter,mathml2omml
import gompertz_explained_content as content
exec(compile((ROOT/'work'/'gompertz_explained_more.py').read_text(encoding='utf-8'),'more','exec'),content.__dict__)
chapters=content.chapters
OUT=ROOT/'outputs'/'gompertz-explained';OUT.mkdir(parents=True,exist_ok=True)
DOCX=OUT/'gompertz-explained.ru.docx'
SOURCE=ROOT/'outputs'/'gompertz-checked-report'/'gompertz-checked-report.ru.docx'
source_sha=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
assert source_sha=='e68cd69daad9119bd92fa2f956352a6a57dae789583e264b8a5536e3e2899e8f'
MATH_NS='http://schemas.openxmlformats.org/officeDocument/2006/math'
doc=Document(SOURCE)
for element in list(doc._element.body):
    if element.tag!=qn('w:sectPr'):doc._element.body.remove(element)
sec=doc.sections[0]
sec.top_margin=Inches(.65);sec.bottom_margin=Inches(.65)
sec.left_margin=Inches(.72);sec.right_margin=Inches(.72)
normal=doc.styles['Normal'];normal.font.size=Pt(11)
normal.paragraph_format.line_spacing=1.12
normal.paragraph_format.space_after=Pt(6)
doc.styles['Title'].font.size=Pt(23)
doc.styles['Heading 1'].font.size=Pt(16)
doc.styles['Heading 1'].paragraph_format.space_before=Pt(15)
doc.styles['Heading 1'].paragraph_format.space_after=Pt(8)
doc.styles['Heading 2'].font.size=Pt(12)
doc.styles['Heading 2'].paragraph_format.space_before=Pt(9)
for name in ['Normal','Title','Subtitle','Heading 1','Heading 2']:
    doc.styles[name].font.color.rgb=RGBColor(0,0,0)
    doc.styles[name].font.name='Times New Roman'
for name in ['Title','Heading 1','Heading 2']:
    doc.styles[name].paragraph_format.keep_with_next=True

# Reuse only tested pure authoring helpers; never execute the original builder.
tree=ast.parse((ROOT/'work'/'build_checked_docx.py').read_text(encoding='utf-8'))
helpers=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in ['add_math','body','link']]
exec(compile(ast.Module(body=helpers,type_ignores=[]),'tested_helpers','exec'),globals())

equations=[]
_math=add_math
def add_math(para,tex,size=11):
    equations.append(tex)
    # These font-independent mathematical operators avoid renderer quirks.
    tex=tex.replace(r'\Longrightarrow','⇒').replace(r'\mid',r'\vert')
    tex=tex.replace(r'\mathcal H',r'\mathcal{H}').replace(r'\mathcal B',r'\mathcal{B}')
    return _math(para,tex,size)

def bookmark(para,name,idx):
    a=OxmlElement('w:bookmarkStart');a.set(qn('w:id'),str(idx));a.set(qn('w:name'),name)
    b=OxmlElement('w:bookmarkEnd');b.set(qn('w:id'),str(idx))
    para._p.insert(0,a);para._p.append(b)

def internal_link(para,label,target):
    h=OxmlElement('w:hyperlink');h.set(qn('w:anchor'),target)
    r=OxmlElement('w:r');t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);para._p.append(h)

doc.add_paragraph('Закон Гомпертца и механизмы отказа',style='Title')
p=body('Подробный разбор формул, допущений и доказательств',12)
p.paragraph_format.space_after=Pt(10)
body('Пояснения к проверенному отчёту от 26 ноября 2026 года',10)
body('Документ можно читать последовательно без предварительного знания FPT и марковских цепей. Каждая новая величина вводится перед использованием; в конце даны два словаря. Нулклина и её физический смысл подробно разобраны в главе 14.')
body('Исходный краткий отчёт сохранён. Здесь раскрыты промежуточные шаги, разделены совпадавшие обозначения и явно указаны условия, при которых получается точный или приближённый закон Гомпертца. Формальные доказательства Lean не изменялись.')
doc.add_paragraph('Содержание',style='Heading 2')
for i,ch in enumerate(chapters,1):
    p=doc.add_paragraph();p.paragraph_format.space_after=Pt(1)
    p.paragraph_format.line_spacing=1.0
    internal_link(p,f'{i}  {ch["title"]}',f'ch{i:02d}')
    for r in p.runs:r.font.size=Pt(10)
    for r in p._p.findall('.//'+qn('w:r')):
        rp=OxmlElement('w:rPr');size=OxmlElement('w:sz');size.set(qn('w:val'),'20');rp.append(size);r.insert(0,rp)
p=doc.add_paragraph();internal_link(p,'36  Источники','references')
p.paragraph_format.space_after=Pt(0)

# Related chapters flow together; new parts start cleanly without one-page stubs.
part_starts={5,9,13,32,33,34,35}
for i,ch in enumerate(chapters,1):
    heading=doc.add_paragraph(f'{i} {ch["title"]}',style='Heading 1')
    heading.paragraph_format.page_break_before=i==1 or i in part_starts
    heading.paragraph_format.space_before=Pt(0 if i==1 or i in part_starts else 15)
    bookmark(heading,f'ch{i:02d}',i)
    p=body(ch['source'],9.5);p.paragraph_format.space_after=Pt(7)
    for block in re.split(r'\n\s*\n',ch['text']):
        block=block.strip()
        if not block:continue
        if block.startswith('## '):doc.add_paragraph(block[3:],style='Heading 2')
        elif block.startswith('$$') and block.endswith('$$'):
            p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before=Pt(4);p.paragraph_format.space_after=Pt(8)
            p.paragraph_format.keep_together=True
            add_math(p,block[2:-2].strip(),11)
        else:body(block)

p=doc.add_paragraph('36 Источники',style='Heading 1');bookmark(p,'references',36)
p.paragraph_format.page_break_before=True
body('Нумерация источников сохранена из краткого отчёта. Ссылки DOI ведут к первичным публикациям или препринтам. Уровень доступного материала и ограничения обзора пояснены в главе 32.',10)
original=json.loads((SOURCE.parent/'report-content.json').read_text(encoding='utf-8'))
refs=[b for page in original for b in page['blocks'] if b['kind']=='ref']
for ref in refs:
    p=body(ref['text'],10)
    p.paragraph_format.line_spacing=1.05;p.paragraph_format.space_after=Pt(9)
    p.add_run(' ');link(p,ref['doi'],'https://doi.org/'+ref['doi'])
body('Происхождение проверки. Три формальных файла, журналы Lean, 36 символьных проверок и реестр источников находятся в папке gompertz-checked-report рядом с исходным Word отчётом. Эта версия является поясняющей переработкой, а не заявкой о новом универсальном законе. Процедурная библиотека Scientific Agent Skills включена в список под номером 11.',9.5)

doc.core_properties.title='Закон Гомпертца и механизмы отказа'
doc.core_properties.subject='Подробные пояснения к формулам и доказательствам проверенного отчёта'
doc.core_properties.description='35 поясняющих глав, словари и 11 источников; оригинальный отчёт сохранён.'
doc.save(DOCX)
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==source_sha
(OUT/'explained-content.json').write_text(json.dumps(chapters,ensure_ascii=False,indent=2),encoding='utf-8')
(OUT/'equations.json').write_text(json.dumps(equations,ensure_ascii=False,indent=2),encoding='utf-8')
with zipfile.ZipFile(DOCX) as z:
    assert z.testzip() is None
    xml=etree.fromstring(z.read('word/document.xml'))
    nmath=len(xml.findall('.//{'+MATH_NS+'}oMath'))
    assert nmath==len(equations)
    assert not xml.findall('.//'+qn('w:pBdr'))
manifest={'created':'2026-11-26','source':str(SOURCE),'source_sha256':source_sha,'output':str(DOCX),'sha256':hashlib.sha256(DOCX.read_bytes()).hexdigest(),'chapters':len(chapters),'references':len(refs),'native_equations':nmath,'content_characters':sum(len(c['text']) for c in chapters),'formal_sources_changed':False,'visual_qa':'pending'}
(OUT/'quality-check.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
