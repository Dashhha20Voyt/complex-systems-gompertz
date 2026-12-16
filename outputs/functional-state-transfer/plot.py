"""Make a printable and screen version of the out-of-species checks."""
import csv
import os
from pathlib import Path
import pypdfium2 as pdfium
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

OUT = Path(__file__).resolve().parent
for font, names in [("Body",("arial.ttf","DejaVuSans.ttf")),("Strong",("arialbd.ttf","DejaVuSans-Bold.ttf"))]:
    directories = [Path(os.environ.get("WINDIR","C:/Windows"))/"Fonts",
                   Path("/usr/share/fonts/truetype/dejavu")]
    path = next(d / name for d in directories for name in names if (d / name).exists())
    pdfmetrics.registerFont(TTFont(font,str(path)))


def load(name):
    with (OUT/name).open(encoding="utf-8",newline="") as src:
        return list(csv.DictReader(src))


oak = {int(r["year"]):r for r in load("oak_transfer.csv")
       if (r["rule"],r["scope"],r["outcome"]) == ("pooled_locations","own_support","survival")}
sea = {r["half"]:r for r in load("holothuria_transfer.csv")
       if r["day"]=="12" and r["rule"]=="pooled_locations"}
pdf=Canvas(str(OUT/"transfer.pdf"),pagesize=(800,410))
pdf.setTitle("Межвидовая проверка дожития после повреждения")
ink, muted, blue, red = "#1c2a37","#475766","#17587d","#ab432c"


def label(x,y,s,size=10,color=ink,bold=False,align="left"):
    pdf.setFillColor(HexColor(color))
    pdf.setFont("Strong" if bold else "Body",size)
    {"left":pdf.drawString,"mid":pdf.drawCentredString,"right":pdf.drawRightString}[align](x,y,s)


def line(x1,y1,x2,y2,c,w=1,dash=False):
    pdf.setStrokeColor(HexColor(c))
    pdf.setDash([5,3] if dash else [])
    pdf.setLineWidth(w)
    pdf.line(x1,y1,x2,y2)
    pdf.setDash()


def point(x,y,c,shape):
    pdf.setFillColor(HexColor(c))
    if shape=="square":
        pdf.rect(x-3.5,y-3.5,7,7,stroke=0,fill=1)
    else:
        pdf.circle(x,y,4,stroke=0,fill=1)


def yof(frac):
    return 125+142*frac


label(32,374,"Перенос прогноза на другой вид",24,bold=True)
label(32,351,"Доли рассчитаны для двух отдельных условий наблюдения. Шкала по вертикали — проценты.",11,muted)
label(55,319,"Красный клён → красный дуб",15,bold=True)
label(437,319,"Holothuria tubulosa → H. polii",15,bold=True)
label(55,299,"До первого исчезновения всех наземных признаков жизни",9.7)
label(437,299,"Дожитие фрагментов после завершения разделения",10)
for left,right in [(64,353),(460,741)]:
    for pc in (0,25,50,75,100):
        y=yof(pc/100)
        line(left,y,right,y,"#dbe1e6",.65)
        label(left-8,y-3,str(pc),8.8,muted,align="right")

for key,col,dash,shape in [("pred",blue,True,"square"),("observed",red,False,"round")]:
    last=None
    for i,yr in enumerate([1992,1993,1994,1995]):
        v=1 if i==0 else float(oak[yr][key])
        x,y=69+i*92,yof(v)
        if last:
            line(*last,x,y,col,1.8,dash)
        point(x,y,col,shape)
        last=(x,y)
        if key=="pred":
            label(x,107,str(yr),10,muted,align="mid")
def sea_x(day):
    return 463+day*5.95


pdf.setFillColor(HexColor("#eee9dc"))
pdf.rect(sea_x(3),yof(.70),sea_x(11)-sea_x(3),yof(1)-yof(.70),stroke=0,fill=1)
line(sea_x(0),yof(1),sea_x(3),yof(1),red,2.4)
line(sea_x(0),yof(1),sea_x(3),yof(1),blue,1.4,True)
for key,h,col,name,dashed in [("pred_low","A",blue,"85% прогноз",True),
                             ("obs_low","P",red,"80% задние",False),
                             ("obs_low","A",red,"70% передние",False)]:
    y = yof(float(sea[h][key]))
    line(sea_x(11),y,sea_x(31),y,col,1.8,dashed)
    label(sea_x(32), y+(2 if dashed else -4),name,9,col,bold=True)
for day in (0,11,30,45):
    label(sea_x(day),107,str(day),9.5,muted,align="mid")
label(677,94,"Сутки",8,muted)
label(55,84,"9 из 49 дубов имели сопоставимые состояния у клёнов.",10)
label(437,76,"Закрашено окно неопределённости времени ранних смертей.",9.3)
point(59,55,blue,"square");label(70,51,"Прогноз по первому виду без учёта места повреждения",10)
point(440,55,red,"round");label(451,51,"Наблюдение у второго вида",10)
label(32,20,"Лес: Harvard Forest HF002, переписи 1992–1995. Лаборатория: Toscano и Cirino, 2018, табл. 1.",9,muted)
pdf.save()
with pdfium.PdfDocument(OUT/"transfer.pdf") as doc:
    doc[0].render(scale=1.6).to_pil().save(OUT/"transfer.png")
