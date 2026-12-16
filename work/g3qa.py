from PIL import Image
from pypdf import PdfReader
from pathlib import Path
W=Path(__file__).parent
O=W.parent/'outputs/structural-criteria'
p=PdfReader(O/'criteria.pdf')
print([(len(x.extract_text()),x.extract_text()[:62]) for x in p.pages])
print({a.get_object().get('/A',{}).get('/URI','') for x in p.pages for a in x.get('/Annots',[])})
assert len(p.pages)==9
sheet=Image.new('RGB',(3*448,3*632),'#ccc')
for i in range(9):
 sheet.paste(Image.open(W/f'g3page-{i+1}.png').resize((444,628)),(448*(i%3),632*(i//3)))
sheet.save(W/'g3sheet.png')
