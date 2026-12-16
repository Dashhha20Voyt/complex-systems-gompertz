from PIL import Image
from pathlib import Path
from pypdf import PdfReader
p=PdfReader('outputs/dynamic-reserve/review.pdf')
print(len(p.pages),[len(x.extract_text()) for x in p.pages])
print('Links',sum(len(x.get('/Annots',[])) for x in p.pages))
for i in range(4):
    sheet=Image.new('RGB',(964,1364),'#c1c1c1')
    for j in range(4):
        im=Image.open('work/rsview-%02d.png'%(4*i+j+1))
        sheet.paste(im.resize((480,680)),(j%2*482,j//2*682))
    sheet.save('work/rsheet%d.png'%i)
