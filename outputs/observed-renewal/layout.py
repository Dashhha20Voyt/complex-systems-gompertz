"""Build the stand-alone Russian technical report from verified result tables."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(ROOT/(name+'.csv'))

blue,red,ink,muted = '#006879','#bf4e26','#132f40','#506676'
css = """
@page {size:A4;margin:16mm 18mm}
* {box-sizing:border-box}
body {margin:0;background:#e8eff1;color:#142e3c;font:17px/1.45 Georgia,serif}
section {max-width:820px;margin:15px auto;background:white;padding:44px 58px;break-after:page}
section:last-child {break-after:auto}
header,h1,h2,table,small,svg {font-family:Arial,sans-serif}
header {display:flex;justify-content:space-between;font-size:12px;letter-spacing:1.2px;font-weight:bold;color:#126471}
h1 {font-size:30px;line-height:1.13;margin:22px 0 15px}
h2 {font-size:19px;color:#075e69;margin:20px 0 7px}
p {margin:10px 0}
.eq {background:#edf5f5;padding:10px;text-align:center;font-size:1.05em;line-height:1.36;margin:12px 0}
aside {border-left:3px solid #bf4e26;padding:2px 0 2px 14px;margin:16px 0}
small {display:block;color:#46606a;font-size:13px;line-height:1.38;margin:6px 0 12px}
a {color:#006879}
table {border-collapse:collapse;width:100%;margin:12px 0;font-size:14px;font-variant-numeric:tabular-nums}
th,td {padding:7px 8px;text-align:right;border-bottom:1px solid #c7d7da}
th {background:#edf5f5}
td:first-child,th:first-child {text-align:left}
svg {width:100%;height:auto;display:block}
@media print {body{background:white;font-size:11.5pt;line-height:1.39}section{margin:0;padding:0;max-width:none}h1{font-size:21pt}small{font-size:9.3pt}table{font-size:10pt}p{orphans:2;widows:2}}
@media screen and (max-width:620px){section{padding:18px 12px}h1{font-size:25px}table{font-size:12px}td,th{padding:5px 3px}header{font-size:10px}}
"""
pages = []
def page(title,body):
    pages.append(f'<section><header><span>ТЕОРИЯ НАДЁЖНОСТИ И СТАРЕНИЕ · XXIII</span><span>09.12.2026 &nbsp; / &nbsp; {len(pages)+1:02}</span></header><h1>{title}</h1>{body}</section>')

def table(rows):
    out = []
    for i,row in enumerate(rows):
        tag = 'th' if i==0 else 'td'
        out.append('<tr>'+''.join(f'<{tag}>{v}</{tag}>' for v in row)+'</tr>')
    return '<table>'+''.join(out)+'</table>'

def eq(text):
    return '<div class="eq">'+text+'</div>'

def num(x,sign=False):
    return (f'{x:+.2f}' if sign else f'{x:.2f}').replace('.',',').replace('-','−')

def label(x,y,s,c=ink,anchor='middle',size=14):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{c}">{s}</text>'

def line(x,y,a,b,c='#d4e0e2',w=1):
    return f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" stroke="{c}" stroke-width="{w}"/>'

def point(x,y,c,r=4):
    return f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>'

def svg(s,h,title):
    return f'<svg role="img" aria-label="{title}" viewBox="0 0 650 {h}" xmlns="http://www.w3.org/2000/svg"><title>{title}</title>{s}</svg>'




