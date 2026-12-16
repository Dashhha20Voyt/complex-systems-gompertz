"""Find study identifiers versus broad mentions in the project's prior outputs."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
import re
import csv

out=Path(__file__).resolve().parent
root=out.parent
terms={
    "Keller_exact":r"2bvq83bnm|10[.]1002/ecy[.]3219|warmingxphenology|w[a]rming and shifting phenology|(?<![0-9])5224237(?![0-9])|joewrites/thistle",
    "Carduus_species":r"carduus nutans",
    "Carey_exact":r"medfly1000|medfly25|medfly1000[.]txt|10[.]1093/gerona/53a[.]4[.]b245|relationship of age patterns of fecundity to mortality",
    "Ceratitis_species":r"ceratitis capitata",
    "McCracken_exact":r"3xsj3txcn|aay3047|(?<![0-9])4976567(?![0-9])|195[.]longswitch|panel[.]longswitch|the hidden costs of dietary restriction",
    "Barnard_exact":r"bvq83bkq7|rstb[.]2025[.]0327|ClockData_f|Survival_adultOnly|a phenotype-based ageing clock",
    "Bitner_exact":r"d1rq4w|(?<![0-9])4954925(?![0-9])|smurf_paper_raw_data|predicting death by the loss of intestinal function",
    "Stroustrup_paper":r"nature16550|the temporal scaling of caenorhabditis elegans ageing",
    "switch_terms":r"longswitch|diet[ _-]switch|temperature[ _-]shift"
}
regex=re.compile(b"|".join(b"(?P<"+k.encode()+b">"+v.encode()+b")" for k,v in terms.items()),re.I)
ext=set(".csv .tsv .py .r .md .txt .html .json .xml .yaml .yml .js .tex .lean .log .ipynb".split())
hits=[]
counts=Counter()
def scan(label,blob):
    lower=blob.lower()
    literals=(b"2bvq83bnm",b"ecy.3219",b"warmingxphenology",b"warming and shifting phenology",b"5224237",b"joewrites/thistle",
        b"carduus nutans",b"medfly",b"53a.4.b245",b"relationship of age patterns of fecundity to mortality",b"ceratitis capitata",
        b"3xsj3txcn",b"aay3047",b"4976567",b"longswitch",b"hidden costs of dietary restriction",b"bvq83bkq7",b"rstb.2025.0327",
        b"clockdata_f",b"survival_adultonly",b"phenotype-based ageing clock",b"d1rq4w",b"4954925",b"smurf_paper_raw_data",
        b"predicting death by the loss of intestinal function",b"nature16550",b"temporal scaling of caenorhabditis elegans ageing",
        b"diet switch",b"diet-switch",b"diet_switch",b"temperature shift",b"temperature-shift",b"temperature_shift")
    seen=set()
    for word in literals:
        i=lower.find(word)
        if i!=-1:
            for m in regex.finditer(lower[max(i-64,0):i+100]):
                seen.add(m.lastgroup)
    hits.extend((k,label) for k in sorted(seen))
for f in root.rglob("*"):
    if not f.is_file() or out in f.parents: continue
    rel=f.relative_to(root).as_posix()
    scan(rel,rel.encode())
    if f.suffix.lower() in ext and f.stat().st_size <= 64<<20:
        counts["loose_text"]+=1
        scan(rel,f.read_bytes())
    if f.suffix.lower() in {".zip",".docx"}:
        counts[f.suffix.lower()]+=1
        with ZipFile(f) as z:
            for entry in z.infolist():
                member=entry.filename
                label=rel+"!"+member
                scan(label,member.encode())
                xml_ok=f.suffix.lower()!=".docx" or member in {"word/document.xml","word/_rels/document.xml.rels"}
                if Path(member).suffix.lower() in ext and entry.file_size<=64<<20 and xml_ok:
                    counts["archived_text"]+=1
                    scan(label,z.read(entry))
with (out/"history_hits.csv").open("w",encoding="utf-8-sig",newline="") as stream:
    w=csv.writer(stream);w.writerow(["match","previous_file"]);w.writerows(sorted(set(hits)))
print(counts)
for k in terms:
    matches=sorted(n for tag,n in set(hits) if tag==k and "!" not in n)
    print(k,len(matches),"; ".join(matches[:5]))
