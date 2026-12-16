from pathlib import Path
from collections import defaultdict
import csv
import json
import hashlib
import html
from statistics import mean

out=Path(__file__).resolve().parent
root=out.parents[1]
def load(name):
    with (out/name).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
rows=load("predictions.csv")
summary=load("species.csv")
groups=defaultdict(list)
for r in rows:
    setting=r["setting"].split(" / census ")[0] if r["source"]=="Sabah" else r["setting"]
    k=(r["source"],r["species"],setting,r["target"],r["origin"],r["unit"])
    groups[k].append([float(r[x]) for x in ("time","predicted","observed","lower","upper")]+[r["target_n"],r["donor_n"],r["donors"]])
data=[[*k,sorted(v)] for k,v in sorted(groups.items())]
direct={r["species"] for r in rows if not r["source"].startswith("matrix")}
matrix={r["species"] for r in rows if r["source"].startswith("matrix")}
refs={r["species"] for r in load("reference_only_or_pooled.csv")}
print("Species labels (direct, matrix, overlap, references)",len(direct),len(matrix),len(direct&matrix),len(refs))
table=[]
for src in ("Duke","malddaba","CITP","Sabah","FIA","matrix / plant","matrix / animal"):
    valid=[r for r in summary if r["source"]==src and int(r["heldout_points"])]
    err=mean(float(r["mean_error_pp"]) for r in valid)
    table.append(f'<tr><td>{src}</td><td>{len(valid)}</td><td>{sum(int(r["heldout_points"]) for r in valid)}</td><td>{err:.1f}</td></tr>')
    within=sum(float(r["mean_error_pp"])<=5 for r in valid)
    print(src,"species mean error <=5 pp:",within,"of",len(valid))
page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Forecasts for known species</title>
<style>*{box-sizing:border-box}body{max-width:960px;margin:36px auto;padding:0 20px;color:#192e2a;font:16px/1.5 system-ui,sans-serif;background:#fafbf8}h1{font:600 clamp(2.2rem,6vw,4.1rem)/1.02 Georgia,serif;letter-spacing:-.04em;margin:28px 0 16px}h2{font:600 1.65rem Georgia,serif}section{margin:32px 0}article{background:white;border:1px solid #c9d6d0;border-radius:12px;padding:20px}label{display:flex;flex-direction:column;font-weight:600;min-width:0}select{font:inherit;width:100%;padding:7px;margin:4px 0}header{display:grid;grid-template-columns:1fr 1.5fr;gap:12px}svg{width:100%;height:auto;display:block}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:6px;border-bottom:1px solid #dfe7df}small{color:#415752}a{color:#075b56}.caption{font-size:.87rem}footer{margin:24px 0}details{margin:12px 0}summary{cursor:pointer} @media(max-width:600px){header{grid-template-columns:1fr} article{padding:10px} td,th{padding:3px}}</style>
<h1>Can a known species predict its next cohort?</h1>
<p>Forecasts were scored against survival observations in <b>DIRECT species</b>. The rule carries earlier or other groups’ survival forward within the same species. A separate comparison uses published stage matrices for <b>MATRIX species</b>.</p>
<article><header><label>Data source<select id="src"></select></label><label>Species<select id="sp"></select></label></header><label>Held-out group and setting<select id="fold"></select></label>
<svg viewBox="0 0 760 290" id="chart" role="img" aria-label="Forecast and held-out survival at recorded horizons"></svg><p><b style="color:#006d71">● Donor forecast</b>　<b style="color:#a3481c">◆ Held-out estimate</b></p><p id="note"></p>
<table><thead><tr><th>Time</th><th>Forecast</th><th>Held out</th><th>Error, pp</th></tr></thead><tbody id="point"></tbody></table>
<details><summary>Groups behind each forecast</summary><div id="donor" class="caption"></div></details></article>
<section><h2>Accuracy by source</h2><table><thead><tr><th>Source</th><th>Species scored</th><th>Group × horizon estimates</th><th>Mean absolute error, pp</th></tr></thead><tbody>TABLE</tbody></table><p class="caption">First average absolute errors within each species, then give each species equal weight. Repeated horizons and overlapping donor sets are dependent. Errors include uncertainty in held-out estimates. Groups with different time origins and resolutions have separate summaries.</p></section>
<section><h2>What each comparison measures</h2>
<ul><li>Duke measures survival from an exact birth date. Earlier birth decades supply the forecast using only follow-up available before the target decade. Sexes are pooled. Care practices and sex composition can change over time.</li>
<li>CITP holds out a whole laboratory within the same untreated strain and assay. The clock starts on the study time axis. Strains and assay types have separate estimates.</li>
<li>Sabah follows original planted trees alive at the second census. Forecasts use other plots with the same mixture and a nearby census date. Vertical intervals show the range compatible with missing statuses. The point estimate is its midpoint. Germination dates are unavailable.</li>
<li>Malddaba compares longitudinal annual survival estimates by sex and starting age across named wild populations. Survey and age-ascertainment methods vary. Emigration may affect apparent survival. Only contiguous annual intervals enter a curve.</li>
<li>FIA gives a single approximately ten-year probability per starting age band for remeasured trees. Other counties in the same state, census decade and age band supply the forecast. County outcomes apply to trees with recorded follow-up.</li>
<li>COMPADRE and COMADRE compare two stage projections. The held-out estimate comes from published transition probabilities. Time starts with a specified mixture of stages. These model-to-model comparisons do not validate ages at death.</li></ul></section>
<section><h2>Where this leaves the aging law</h2><p>The calculation supplies an empirical target for a structural law. Its inputs include survival in the donor groups of the same species. A biological prediction for an unfamiliar species still requires independently measured failure and recovery rates and a link from those failures to the death of the organism.</p>
<p>The earlier reserve model used size and growth to forecast survival in entirely held-out species. Its mean absolute errors were 27.3 pp for 11 tree species and 14.3 pp for seven primate species at the juvenile landmark. The corresponding environment-matched donor benchmarks scored 11.1 and 11.2 pp. <a href="../whole-organism-clock/predictions.csv">Archived forecasts</a></p>
<p>Previous within-species results remain available for <a href="../drido-diet-scaling/results.csv">dietary intervention in mice</a>, <a href="../echinacea-selection/heldout/three_years.csv">Echinacea cohorts</a>, <a href="../trajectory-transfer/predictions.csv">nematode movement</a> and <a href="../yeast-two-paths/forecast.csv">yeast aging pathways</a>.</p></section>
<footer><h2>Data and methods</h2><p><a href="predictions.csv">All comparisons</a> · <a href="species.csv">Species inventory and errors</a> · <a href="reference_only_or_pooled.csv">Reference estimates, including unvalidated groups</a> · <a href="protocol.md">Protocol</a> · <a href="analyze.py">Analysis code</a></p>
<p class="caption"><a href="https://doi.org/10.5061/dryad.fj974">Zehr et al., Duke Lemur Center, 5 February 2019</a> · <a href="https://www.citpaging.org/portal">CITP Data Portal</a> · <a href="https://doi.org/10.5281/zenodo.17567533">Sabah Biodiversity Experiment</a> · <a href="https://malddaba.univ-lyon1.fr/pages/database.php">malddaba</a> · <a href="https://apps.fs.usda.gov/fia/datamart/datamart.html">US Forest Service FIA</a> · <a href="https://compadre-db.org/">COMPADRE 6.26.3.0 and COMADRE 4.26.4.0</a>. Derived matrix data are shared under <a href="https://creativecommons.org/licenses/by-sa/4.0/">CC BY-SA 4.0</a>; study identifiers appear in the tables. CITP data were provided by the CITP Data Portal with support from the NIH NIA Division of Aging Biology, grants U01 AG045844, U01 AG045864, U01 AG045829 and U24 AG056052.</p></footer>
<script>const data=DATA;const el=id=>document.getElementById(id);const src=el('src'),sp=el('sp'),fold=el('fold');function options(node,values){node.replaceChildren(...values.map(([value,text])=>new Option(text,value)))}function names(v){return [...new Set(v)].sort().map(x=>[x,x])}
options(src,names(data.map(d=>d[0])));function species(){options(sp,names(data.filter(d=>d[0]===src.value).map(d=>d[1])));folds()}function folds(){options(fold,data.map((d,i)=>[d,i]).filter(([d])=>d[0]===src.value&&d[1]===sp.value).map(([d,i])=>[i,d[3]+' · '+d[2]+' · start '+d[4]]));draw()}function draw(){const d=data[+fold.value],r=d[6],max=Math.max(...r.map(p=>p[0]));const x=t=>58+660*t/max,y=s=>238-198*s;let svg='';for(let j=0;j<=4;j++){let v=j/4;svg+='<path d="M58 '+y(v)+' H724" stroke="#d7e3de"/><text x="50" y="'+(y(v)+4)+'" text-anchor="end" font-size="12">'+Math.round(v*100)+'%</text>'} const tx=[...new Set(r.map(p=>p[0]))];for(const t of tx)svg+='<text x="'+x(t)+'" y="265" text-anchor="middle" font-size="12">'+(+t.toFixed(1))+'</text>';for(const p of r){let X=x(p[0]);svg+='<path d="M'+X+' '+y(p[3])+' V'+y(p[4])+'" stroke="#a3481c" stroke-width="3"/><circle cx="'+(X-3)+'" cy="'+y(p[1])+'" r="5" fill="#006d71"/><path transform="translate('+(X+3)+' '+y(p[2])+')" d="M0 -5 L5 0 0 5 -5 0 Z" fill="#a3481c"/>'}el('chart').innerHTML=svg;el('note').textContent='Time: '+d[5]+'. Starting point: '+d[4]+'. '+(d[0].startsWith('matrix')?'Held-out result is a stage projection.':'');el('point').replaceChildren();el('donor').replaceChildren();for(const p of r){let tr=el('point').insertRow();for(const s of [Number(p[0].toFixed(2)),(p[1]*100).toFixed(1)+'%',(p[2]*100).toFixed(1)+'%',(Math.abs(p[2]-p[1])*100).toFixed(1)])tr.insertCell().textContent=s;const div=document.createElement('p');div.textContent='Time '+Number(p[0].toFixed(2))+' · '+p[7]+(p[5]?' · target n='+p[5]+'; donor n='+p[6]:'');el('donor').append(div)}}src.onchange=species;sp.onchange=folds;fold.onchange=draw;src.value='CITP';species();</script></html>'''
page=page.replace("DIRECT",str(len(direct))).replace("MATRIX",str(len(matrix))).replace("TABLE","".join(table)).replace("const data=DATA;","const data="+json.dumps(data,ensure_ascii=True,separators=(",",":")).replace("<","\\u003c")+";")
(out/"report.html").write_text(page,encoding="utf-8")
