"""Render the published-summary transfer calculation to PDF and PNG.

Requires reportlab, pypdfium2, pillow and a Unicode TrueType font.
"""
import csv
import os
from pathlib import Path

import pypdfium2 as pdfium
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

BASE = Path(__file__).resolve().parent
FILES = [Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts",
         Path("/usr/share/fonts/truetype/dejavu")]
for font_name, filenames in [("Regular", ["arial.ttf", "DejaVuSans.ttf"]),
                             ("Bold", ["arialbd.ttf", "DejaVuSans-Bold.ttf"])]:
    fontfile = next(d / f for d in FILES for f in filenames if (d / f).exists())
    pdfmetrics.registerFont(TTFont(font_name, str(fontfile)))

with (BASE / "curves.csv").open(newline="", encoding="utf-8") as src:
    rows = list(csv.DictReader(src))

pdf = Canvas(str(BASE / "survival.pdf"), pagesize=(780, 435))
pdf.setTitle("Дожитие крыс после полной утраты почечной функции")
ink, muted, blue, teal = "#182c3a", "#445865", "#164f81", "#007f72"


def label(x, y, string, size=10, color=ink, bold=False, align="left"):
    pdf.setFillColor(HexColor(color))
    pdf.setFont("Bold" if bold else "Regular", size)
    {"left": pdf.drawString, "center": pdf.drawCentredString,
     "right": pdf.drawRightString}[align](x, y, string)


def panel(left, name, subtitle, title, env):
    subset = [r for r in rows if r["environment"] == env]
    width, height, bottom = 300, 160, 122
    xpos = lambda v: left + float(v) * width / 168
    ypos = lambda v: bottom + float(v) * height
    label(left, 333, name, 13, bold=True)
    label(left, 315, subtitle, 10, muted)
    label(left, 295, "Живы, %", 9, muted)
    for pct in (0, 25, 50, 75, 100):
        y = ypos(pct / 100)
        pdf.setStrokeColor(HexColor("#dae3e5"))
        pdf.setLineWidth(.6)
        pdf.line(left, y, left + width, y)
        label(left - 7, y - 3, str(pct), 9, muted, align="right")
    for hour in range(0, 169, 24):
        label(xpos(hour), bottom - 14, str(hour), 9, muted, align="center")

    def stairs(key):
        points = []
        for r in subset:
            x, y = xpos(r["hour"]), ypos(r[key])
            if points:
                points.append((x, points[-1][1]))
            points.append((x, y))
        return points

    def path(points):
        p = pdf.beginPath()
        p.moveTo(*points[0])
        for v in points[1:]:
            p.lineTo(*v)
        return p

    # Show the full validation envelope, even when both edges coincide.
    area = path(stairs("obs_low") + list(reversed(stairs("obs_high"))))
    area.close()
    pdf.setFillColor(HexColor("#c5eee6"))
    pdf.drawPath(area, stroke=0, fill=1)
    pdf.setStrokeColor(HexColor(teal))
    pdf.setLineWidth(1)
    for key in ["obs_low", "obs_high"]:
        pdf.drawPath(path(stairs(key)))
    pdf.setStrokeColor(HexColor(blue))
    pdf.setLineWidth(2.4)
    pdf.setDash([5, 2])
    pdf.drawPath(path(stairs("pred_mid")))
    pdf.setDash()
    label(left + width / 2, 88, "Часы после потери обеих почек",
          10, muted, align="center")
    label(left, 62, title, 10, bold=True)


label(37, 399, "Дожитие после полной утраты почечной функции", 23, bold=True)
label(37, 376, "Самцы крыс линии Fischer, 4–5 месяцев. Серия I задаёт прогноз для серии II.", 12, muted)
panel(65, "Без микрофлоры", "Серия I  ·  4 крысы       Серия II  ·  7 крыс",
      "Среднее дожитие в двух сериях — 122 и 132 ч", "GF")
panel(445, "С обычной микрофлорой", "Серия I  ·  4 крысы       Серия II  ·  6 крыс",
      "Среднее дожитие в двух сериях — 89 и 68 ч", "CONV")
pdf.setStrokeColor(HexColor(blue))
pdf.setLineWidth(2.4)
pdf.setDash([5, 2])
pdf.line(38, 40, 60, 40)
pdf.setDash()
label(66, 36, "Прогноз, середина границ серии I", 10)
pdf.setFillColor(HexColor("#c5eee6"))
pdf.setStrokeColor(HexColor(teal))
pdf.setLineWidth(.8)
pdf.rect(317, 35, 18, 8, fill=1)
label(342, 36, "Допустимая доля живых в серии II по опубликованной таблице", 10)
label(38, 15, "Границы отражают неполноту данных. Источник: Einheber и Carter, 1966, таблицы I–II. Шаг графика — 1 час.", 9, muted)
pdf.showPage()
pdf.save()
with pdfium.PdfDocument(BASE / "survival.pdf") as document:
    bitmap = document[0].render(scale=1.6)
    bitmap.to_pil().save(BASE / "survival.png")
