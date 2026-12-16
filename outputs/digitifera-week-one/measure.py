"""Reproduce the two photographic readings and the calculations from tables S5/S6.

Requires numpy and Pillow, and the 2030 x 1199 full-size Fig. 4 alongside the script.
Source: van der Steeg et al., https://doi.org/10.1007/s00338-025-02703-z
Original photographs CC BY 4.0, https://creativecommons.org/licenses/by/4.0/
Added outlines are our approximate visual traces, not the authors' annotations.
"""
import csv
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parent
source = Image.open(ROOT / "published_figure_4.png").convert("RGB")
assert source.size == (2030, 1199)
before = source.crop((1051, 615, 1526, 1090))
after = source.crop((1554, 615, 2029, 1090))

# Paired coordinates of SIFT features on the fixed substrate outside the colony.
# Unique rounded pixel locations; spaced over the frame, including both sides.
anchors = np.array([
    [56,180,31,153], [67,173,42,148], [62,301,40,279], [101,104,79,79],
    [154,398,143,373], [252,421,247,398], [252,46,239,28], [257,41,244,24],
    [287,40,274,25], [305,427,302,404], [316,405,311,383], [322,383,320,360],
    [342,407,339,385], [353,418,347,395], [381,161,376,152]], dtype=float)


def register(pairs):
    rows, target = [], []
    for x, y, u, v in pairs:
        rows.extend(([x,y,1, 0,0,0, -u*x,-u*y], [0,0,0, x,y,1, -v*x,-v*y]))
        target.extend((u,v))
    coefficients = np.linalg.lstsq(rows, target, rcond=None)[0]
    return np.append(coefficients, 1).reshape(3,3)


def project(points, transform):
    homogeneous = np.column_stack((points, np.ones(len(points)))) @ transform.T
    return homogeneous[:,:2] / homogeneous[:,2:]


def area(points):
    x,y = np.asarray(points, dtype=float).T
    return abs(x @ np.roll(y,-1) - y @ np.roll(x,-1)) / 2


initial = [(101,250),(106,212),(115,179),(132,148),(136,125),(153,103),(168,106),
           (188,94),(213,86),(241,87),(263,103),(291,110),(298,123),(322,131),
           (340,143),(340,162),(355,179),(360,192),(378,198),(385,209),(382,236),
           (377,246),(384,254),(371,282),(365,301),(353,321),(339,344),(326,365),
           (305,378),(285,392),(261,398),(236,397),(218,401),(190,400),(172,388),
           (159,375),(141,363),(128,351),(117,331),(113,314),(102,294),(99,275)]
# Visible corallites and contiguous tissue under two readings of the ambiguous margin.
strict = [(110,154),(120,125),(132,106),(137,88),(153,80),(175,87),(186,83),
          (208,88),(230,89),(246,86),(255,95),(263,87),(283,92),(301,107),
          (312,120),(331,128),(344,151),(356,168),(363,193),(378,206),
          (384,228),(378,240),(370,248),(378,263),(365,273),(353,293),
          (334,304),(311,308),(286,307),(271,305),(254,307),(238,302),
          (227,295),(222,274),(213,253),(211,233),(200,215),(185,203),
          (177,184),(163,169),(148,161),(137,156),(127,159)]
inclusive = [(96,166),(107,139),(108,116),(122,102),(130,78),(151,74),(172,81),
             (193,73),(211,82),(234,83),(248,78),(279,79),(296,87),(313,106),
             (334,118),(351,134),(366,155),(374,181),(385,204),(390,228),
             (383,249),(385,265),(369,287),(357,306),(340,322),(322,333),
             (300,338),(276,332),(259,320),(236,322),(226,312),(218,296),
             (207,282),(204,265),(191,242),(183,224),(169,211),(161,194),
             (150,176),(135,168),(120,166),(106,174)]
transform = register(anchors)
denom = area(project(initial, transform))
fractions = [area(polygon)/denom for polygon in (strict,inclusive)]
print("4S retained fraction, two traces:", *fractions)
errors = []
for i, pair in enumerate(anchors):
    h = register(np.delete(anchors,i,axis=0))
    errors.append(np.linalg.norm(project(pair[None,:2],h)[0]-pair[2:]))
print("Median leave-one-anchor-out error (px):",np.median(errors))
print("Registration factor for baseline area:",denom/area(initial))

# S5 uses control as the reference. These are author-model estimated means at
# random intercept zero; they are not validation predictions.
effects = {"Control":0.0, "4L":-.38240, "4S":-.39138, "2L":-.20460, "2S":-.21789}
with (ROOT / "published_group_estimates.csv").open("w",newline="",encoding="utf-8") as file:
    w = csv.writer(file); w.writerow(["protection","estimated_fraction_remaining_S5"])
    w.writerows((k,round(1-.77813-offset,5)) for k,offset in effects.items())
beta, se = 2.7696, .6369
print("OR per +10 percentage points retained, Wald 95% CI:",
      [math.exp(.1*b) for b in (beta, beta-1.96*se, beta+1.96*se)])

for image, polygons in [(before,[(initial,"#35e1dc")]),
                        (after,[(inclusive,"#ffe34c"),(strict,"#35e1dc")])]:
    pen = ImageDraw.Draw(image)
    for polygon, color in polygons:
        pen.line([*polygon,polygon[0]],fill=color,width=3)
out = Image.new("RGB",(990,640),"white")
out.paste(before,(12,44));out.paste(after,(503,44))
pen = ImageDraw.Draw(out)
font_dir = Path("C:/Windows/Fonts")
def font(size):
    try:
        return ImageFont.truetype(str(font_dir/"arial.ttf"),size)
    except OSError:
        return ImageFont.load_default(size=size)
for x,title in [(12,"4S · При высадке"),(503,"Та же колония · Через 7 дней")]:
    pen.text((x,10),title,fill="#162d36",font=font(23))
pen.text((12,530),"Справа  ·  бирюзовый контур — более строгая разметка, жёлтый — более широкая.",
         fill="#162d36",font=font(19))
pen.text((12,561),"Фото: van der Steeg et al. (2025), рис. 4d,f. Панели обрезаны, контуры добавлены.",
         fill="#384952",font=font(17))
pen.text((12,587),"doi.org/10.1007/s00338-025-02703-z   ·   CC BY 4.0   ·   creativecommons.org/licenses/by/4.0/",
         fill="#384952",font=font(16))
out.save(ROOT / "traced_pair.png")
