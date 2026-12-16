from PIL import Image
from pypdf import PdfReader
from pathlib import Path
W=Path(__file__).parent
O=W.parent/'outputs/stage-transfer'
p=PdfReader(O/'stages.pdf')
print([(len(x.extract_text()),x.extract_text()[:62]) for x in p.pages])
print({a.get_object().get('/A',{}).get('/URI','') for x in p.pages for a in x.get('/Annots',[])})
assert len(p.pages)==10
sheet=Image.new('RGB',(3*448,4*632),'#ccc')
for i in range(10):
 sheet.paste(Image.open(W/f'g7page-{i+1:02}.png').resize((444,628)),(448*(i%3),632*(i//3)))
sheet.save(W/'g7sheet.png')




