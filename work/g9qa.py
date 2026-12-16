from PIL import Image
from pypdf import PdfReader
from pathlib import Path
W=Path(__file__).parent
O=W.parent/'outputs/remodelling-law'
p=PdfReader(O/'renewal.pdf')
print([(len(x.extract_text()),x.extract_text()[:62]) for x in p.pages])
print({a.get_object().get('/A',{}).get('/URI','') for x in p.pages for a in x.get('/Annots',[])})
assert len(p.pages)==13
sheet=Image.new('RGB',(3*448,5*632),'#ccc')
for i in range(13):
 sheet.paste(Image.open(W/f'g9page-{i+1:02}.png').resize((444,628)),(448*(i%3),632*(i//3)))
sheet.save(W/'g9sheet.png')






