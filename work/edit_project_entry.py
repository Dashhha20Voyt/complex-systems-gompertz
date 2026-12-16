from pathlib import Path
from copy import deepcopy
from zipfile import ZipFile
import io,hashlib,shutil
from lxml import etree as E
from docx import Document
from docx.shared import Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.text.paragraph import Paragraph
W=Path(__file__).resolve().parent
O=W.parent/'outputs'/'project-proposal';O.mkdir(exist_ok=True)
src=Path('D:/Загрузки2/Project proposals 2026.docx')
orig=W/'project_proposals_before.docx'
if not orig.exists():shutil.copyfile(src,orig)
d=Document(orig);ps=d.paragraphs
assert ps[406].text=="Complex systems and Gompertz's law"
intro='Adult mortality rises approximately exponentially in many mammals, stays nearly constant in laboratory hydra, and can decline with age in some trees. What properties of an organism could account for these differences? In Gavrilov and Gavrilova’s reliability model, several components can perform the same essential function. As the organism loses these backups, a single failure becomes more likely to be fatal. A growing organism can also add or replace components. Whether this helps depends on which functions they support and which failures they share.'
hyp='We hypothesize that the shape of the mortality curve depends jointly on the distribution of backup pathways across essential functions and the rate at which these pathways are lost or renewed. For example, two branches can both capture light, yet both may fail if they share a damaged water supply. We predict that adding independent pathways will delay the rise in mortality more than adding the same number of pathways with a shared point of failure. We will ask when renewal can flatten or reverse this rise.'
tasks=[
'Represent the organism as a graph. Define lifespan as the first passage time to a state in which an essential function has lost its last working pathway. Reproduce the Gavrilov model with irreversible failures.',
'Allow components to recover or create replacements. At fixed initial network size, vary the placement of backups, the number of failures needed to disable a function, and the ratio of renewal to loss rates.',
'Derive mortality rates for simple graphs and simulate larger ones. Map the conditions for exponential (Gompertz) or power-law (Weibull) growth in mortality, a plateau, or declining risk. Can similar early mortality curves diverge at older ages?',
'Compare the predicted shapes with published curves for humans, hydra, and trees. Identify which mechanisms the curves can distinguish and which would require independent measurements of damage and renewal.'
]
papers=[
('Johnson (1963). Redundancy and biological aging.','10.1126/science.141.3584.910'),
('Gavrilov & Gavrilova (2001). The reliability theory of aging and longevity.','10.1006/jtbi.2001.2430'),
('Boonekamp et al. (2015). The heuristic value of redundancy models of aging.','10.1016/j.exger.2015.09.005'),
('Bernard et al. (2020). Testing Finch’s hypothesis: The role of organismal modularity on the escape from actuarial senescence.','10.1111/1365-2435.13486'),
('Nielsen et al. (2024). The Gompertz Law emerges naturally from the inter-dependencies between sub-components in complex organisms.','10.1038/s41598-024-51669-5')]
def link(p,txt,url):
 rel=d.part.relate_to(url,RT.HYPERLINK,is_external=True)
 h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rel)
 r=p.add_run(txt);r.underline=True;r.font.color.rgb=RGBColor.from_string('1155CC')
 h.append(r._r);p._p.append(h)
def new(before):
 p=before.insert_paragraph_before()
 p.paragraph_format.space_after=Pt(3)
 p.paragraph_format.space_before=Pt(0)
 return p
def label(p,txt):
 r=p.add_run(txt);r.bold=True
ps[405].paragraph_format.page_break_before=True
ps[405].paragraph_format.space_before=Pt(0);ps[405].paragraph_format.space_after=Pt(2)
ps[406].paragraph_format.space_before=Pt(0)
hyp=hyp.replace('will delay the rise in mortality more than adding the same number of pathways with a shared point of failure.', 'will reduce mortality more than adding the same number of pathways with a shared point of failure, at matched ages and component failure rates.')
for i,t in ((407,intro),(408,' '+hyp)):
 ps[i].runs[1].text=t
 ps[i].paragraph_format.space_after=Pt(7)
p=new(ps[409]);label(p,'Project tasks/questions:')
numbering=d.part.numbering_part.element
old=numbering.xpath('./w:num[@w:numId="24"]')[0]
aid=old.find(qn('w:abstractNumId')).get(qn('w:val'))
fmt=numbering.xpath('./w:abstractNum[@w:abstractNumId="'+aid+'"]/w:lvl[@w:ilvl="0"]/w:numFmt')[0].get(qn('w:val'))
print('List format',fmt)
num=numbering.add_num(int(aid));num.add_lvlOverride(ilvl=0).add_startOverride(1)
for t in tasks:
 p=new(ps[409])
 p._p.remove(p._p.pPr);p._p.insert(0,deepcopy(ps[84]._p.pPr))
 p._p.pPr.numPr.numId.val=num.numId
 p.paragraph_format.space_after=Pt(3);p.add_run(t)
p=ps[409];p.clear();label(p,'Data availability: ');p.add_run('The main analysis uses simulated networks. ')
link(p,'Jones et al. (2014), Fig. 1','https://doi.org/10.1038/nature12789')
p.add_run(' provides comparative mortality curves. An optional analysis can use ')
link(p,'open harvester ant colony records','https://doi.org/10.5061/dryad.brv15dvqd')
p.add_run(' to compare how well models with and without renewal predict survival in held-out colonies, accounting for censoring.')
p.paragraph_format.space_before=Pt(4);p.paragraph_format.space_after=Pt(6)
p=ps[410];p.clear();label(p,'Related paper(s):');p.paragraph_format.space_after=Pt(2)
for txt,doi in papers:
 p=new(ps[411]);link(p,txt,'https://doi.org/'+doi);p.paragraph_format.space_after=Pt(1)
for i in (411,412):
 ps[i].paragraph_format.space_before=Pt(5 if i==411 else 0)
 ps[i].paragraph_format.space_after=Pt(2)
for p in ps[413:]:
 assert not p.text and p._p.find('.//'+qn('w:sectPr')) is None
 p._p.getparent().remove(p._p)
buf=io.BytesIO();d.save(buf)
full=O/'Project proposals 2026.docx'
changed={'word/document.xml','word/numbering.xml','word/_rels/document.xml.rels'}
with ZipFile(orig) as a,ZipFile(buf) as b,ZipFile(full,'w') as z:
 for info in a.infolist():z.writestr(info,(b if info.filename in changed else a).read(info.filename))
with ZipFile(orig) as a,ZipFile(full) as b:
 assert all(a.read(n)==b.read(n) for n in a.namelist() if n not in changed)
 def prefix(f):
  root=E.fromstring(f.read('word/document.xml'));body=root.find(qn('w:body'))
  return [E.tostring(x,method='c14n',exclusive=True) for x in body[:list(body).index(body.findall(qn('w:p'))[405])]]
 assert prefix(a)==prefix(b)
out=Document()
out.styles['Normal'].font.name='Arial';out.styles['Normal'].font.size=Pt(11)
out.styles['Normal'].paragraph_format.line_spacing=1.15
out.styles['Normal'].paragraph_format.space_after=Pt(0)
for name in ['Heading 2']:
 a=out.styles[name].element;a.getparent().replace(a,deepcopy(d.styles[name].element))
s=out.sections[0];ref=d.sections[0]
for k in ['page_width','page_height','top_margin','bottom_margin','left_margin','right_margin']:setattr(s,k,getattr(ref,k))
nn=out.part.numbering_part.element
for x in list(nn):nn.remove(x)
nn.append(deepcopy(numbering.xpath('./w:abstractNum[@w:abstractNumId="'+aid+'"]')[0]));nn.append(deepcopy(num))
for p in d.paragraphs[405:]:
 x=deepcopy(p._p)
 for h in x.xpath('.//w:hyperlink'):
  url=d.part.rels[h.get(qn('r:id'))].target_ref
  h.set(qn('r:id'),out.part.relate_to(url,RT.HYPERLINK,is_external=True))
 s._sectPr.addprevious(x)
out.paragraphs[0].paragraph_format.page_break_before=False
out.core_properties.title=ps[406].text;out.core_properties.author=''
out.save(O/'Gompertz project proposal.docx')
for f in O.glob('*.docx'):
 dd=Document(f);print(f.name,len(dd.paragraphs),len(' '.join(p.text for p in dd.paragraphs[-18:]).split()))
print('Original SHA256',hashlib.sha256(orig.read_bytes()).hexdigest())

