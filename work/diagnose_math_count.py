import pathlib
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
R=pathlib.Path(__file__).resolve().parents[1]
d=Document(R/'outputs/gompertz-explained/gompertz-explained.ru.docx')
nodes=d._element.findall('.//'+qn('m:oMath'))
for i,node in enumerate(nodes):
    if i%2==0:
        r=OxmlElement('w:r');t=OxmlElement('w:t');t.text='diagnostic';r.append(t);node.addprevious(r);node.getparent().remove(node)
d.save(R/'tmp/explained-diagnostic/half-math.docx')
print(len(nodes))
