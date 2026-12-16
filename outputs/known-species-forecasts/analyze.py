"""Transfer survival curves between groups of known species. Run from any directory."""
from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime
from statistics import mean
import csv
import io
import json
import math
import re
import runpy
import zipfile

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
CACHE = ROOT / "work/known-species-curves"
rows, refs = [], []
coverage = defaultdict(set)

def read(path, encoding="utf-8-sig"):
    with path.open(encoding=encoding, newline="") as f:
        return list(csv.DictReader(f))

def save(name, records):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)

def add(src, sp, setting, target, donors, origin, t, unit, pred, obs, lo=None, hi=None, n=None, donor_n=None):
    assert 0 <= obs <= 1 and 0 <= pred <= 1 and target not in donors
    lower, upper = obs if lo is None else lo, obs if hi is None else hi
    rows.append(dict(source=src,species=sp,setting=setting,target=target,donors=" | ".join(sorted(donors)),origin=origin,
                     time=t,unit=unit,predicted=pred,observed=obs,lower=lower,upper=upper,target_n=n,donor_n=donor_n,
                     error_pp=100*abs(pred-obs),distance_to_bounds_pp=100*max(0,lower-pred,pred-upper)))

def reference(src, sp, setting, origin, t, unit, estimate, count):
    refs.append(dict(source=src,species=sp,setting=setting,origin=origin,time=t,unit=unit,reference_survival=estimate,source_groups=count))

def km(records, horizons):
    table=defaultdict(lambda:[0,0])
    for t,event in records:
        table[t][0]+=int(event)
        table[t][1]+=1
    ordered=sorted(table); i=0; risk=len(records); s=1.; pred={}
    for h in horizons:
        while i<len(ordered) and ordered[i]<=h:
            death,exit_n=table[ordered[i]]
            s*=1-death/risk
            risk-=exit_n; i+=1
        if ordered and (h<=ordered[-1] or s==0):
            pred[h]=s
    return pred

def duke():
    taxa=runpy.run_path(str(ROOT/"outputs/family-traits/known_age.py"))["TAXA"]
    directory=ROOT/"work/family-traits"
    groups=defaultdict(list); seen=set()
    for r in read(next(directory.glob("DataRecord_2*")),"latin1"):
        if r["Taxon"] not in taxa or r["Birth_Institution"]!="Duke Lemur Center" or r["Estimated_DOB"] or r["Hybrid"]!="N" or not r["AgeMax_LiveOrDead_y"]:
            continue
        assert r["DLC_ID"] not in seen; seen.add(r["DLC_ID"])
        birth=datetime.strptime(r["DOB"],"%d%b%Y")
        death=bool(r["DOD"])
        age=(datetime.strptime(r["DOD"],"%d%b%Y")-birth).days/365.25 if death else float(r["AgeMax_LiveOrDead_y"])
        if age>=0: groups[taxa[r["Taxon"]][0]].append((birth,age,death))
    for sp,people in groups.items():
        coverage["Duke"].add(sp)
        decades=sorted({10*(b.year//10) for b,_,_ in people})
        if len(people)>=5:
            for h,v in km([(age,d) for _,age,d in people],[1,3,5,10]).items():
                reference("Duke",sp,"all eligible Duke birth decades",0,h,"years since birth",v,len(decades))
        for dec in decades:
            start=datetime(dec,1,1)
            train=[]; test=[]; donor_decades=set()
            for b,age,d in people:
                if b<start:
                    cutoff=(start-b).days/365.25
                    train.append((min(age,cutoff),d and age<cutoff))
                    donor_decades.add(str(10*(b.year//10)))
                elif b.year<dec+10: test.append((age,d))
            if min(len(train),len(test))<10:continue
            hs=[1,3,5,10]; pr=km(train,hs); tar=km(test,hs)
            for h in sorted(pr.keys() & tar.keys()):
                add("Duke",sp,"Duke-born; sexes pooled",str(dec),donor_decades,0,h,"years since birth",pr[h],tar[h],n=len(test),donor_n=len(train))

def citp():
    data=defaultdict(lambda:defaultdict(list)); seen=set()
    with zipfile.ZipFile(CACHE/"citp.zip") as z, z.open("citp_all_lifespan.csv") as f:
        for r in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")):
            if r["Compound"]!="untreated" or r["Condition"]!="standard" or r["Mutant"]!="WT":continue
            assert r["death_id"] not in seen; seen.add(r["death_id"])
            assert r["Dead"] in ("0","1") and int(r["Dead"])+int(r["Censor"])==1
            sp=r["Species"].replace("C. ","Caenorhabditis ")
            data[sp,r["Strain"],r["dataset_name"]][r["Lab"]].append((float(r["DeathAge"]),int(r["Dead"])))
    for (sp,strain,study),labs in data.items():
        coverage["CITP"].add(sp)
        curves={l:km(rr,[5,10,15,20,25,30]) for l,rr in labs.items() if len(rr)>=10}
        for h in (5,10,15,20,25,30):
            estimates=[curve[h] for curve in curves.values() if h in curve]
            if estimates:reference("CITP",sp,strain+" / "+study,0,h,"days since assay start",mean(estimates),len(estimates))
        for target,curve in curves.items():
            for h,obs in curve.items():
                ds=[k for k in curves if k!=target and h in curves[k]]
                if ds:add("CITP",sp,strain+" / "+study,target,ds,0,h,"days since assay start",mean(curves[k][h] for k in ds),obs,n=len(labs[target]),donor_n=sum(len(labs[k]) for k in ds))

def sabah():
    path=ROOT/"outputs/whole-organism-clock/observations.csv"
    mix=defaultdict(set)
    for r in read(ROOT/"work/whole-clock-20261216/intensive.csv"):
        mix["plot "+r["pl"]].add(r["SpeciesMix"])
    assert all(len(v)==1 for v in mix.values())
    groups=defaultdict(dict)
    for r in read(path):
        if r["series"]!="tree":continue
        coverage["Sabah"].add(r["sp"])
        if r["usable"]=="True" and int(r["n"])>=5:
            groups[r["sp"],r["visit"],next(iter(mix[r["env"]]))][r["env"]]=r
            reference("Sabah",r["sp"],r["env"]+" / visit "+r["visit"],"2004 living saplings",float(r["t"]),"years since second census",float(r["obs"]),1)
    for (sp,visit,setting),sites in groups.items():
        for site,r in sites.items():
            ds=[s for s,v in sites.items() if s!=site and abs(float(v["t"])-float(r["t"]))<=.30]
            if ds:add("Sabah",sp,setting+" / census "+visit,site,ds,"2004 living saplings",float(r["t"]),"years since second census",
                      mean(float(sites[s]["obs"]) for s in ds),float(r["obs"]),float(r["lo"]),float(r["hi"]),int(r["n"]),sum(int(sites[s]["n"]) for s in ds))

def usable_site(s):
    return bool(s.strip()) and not re.search(r"\b(all|pooled|combined|overall|various|unknown|unspecified|model|scenario|assumed|simulated|composite)\b|^(-|na|n/a|none)$",s,re.I)

def fia():
    # Each source sample is de-duplicated by tree lineage. Choose a single sample
    # for each species before reading the outcomes to avoid overlap between samples.
    by_species=defaultdict(lambda:defaultdict(list))
    for r in read(ROOT/"work/g7src/forest17.csv"):
        if not (9.5<=float(r["dt"])<=10.5 and r["TOTAGE"] and 0<float(r["TOTAGE"])<999):continue
        by_species[r["species"]][r["sample"]].append(r)
    for sp,samples in by_species.items():
        coverage["FIA"].add(sp)
        sample=max(sorted(samples),key=lambda k:len(samples[k]))
        groups=defaultdict(lambda:defaultdict(list))
        for r in samples[sample]:
            county=r["cluster"].split("_")[2]
            agebin=int(float(r["TOTAGE"]))//25*25
            decade=int(float(r["MEASYEAR"]))//10*10
            groups[r["state"],agebin,decade][county].append(r)
        for (state,age,decade),sites in groups.items():
            good={k:rr for k,rr in sites.items() if len(rr)>=10 and len({r["cluster"] for r in rr})>=3}
            values={k:mean(1-int(r["y"]) for r in rr) for k,rr in good.items()}
            if values:reference("FIA",sp,f"{state} / {decade}s / {sample} / age {age}-{age+24}",age,10,"years since census (9.5–10.5)",mean(values.values()),len(values))
            for site,obs in values.items():
                ds=[k for k in good if k!=site]
                if ds:add("FIA",sp,f"{state} / {decade}s / {sample} / age {age}-{age+24}",site,ds,age,10,"years since census (9.5–10.5)",mean(values[k] for k in ds),obs,n=len(good[site]),donor_n=sum(len(good[k]) for k in ds))

def malddaba():
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
    for m in json.loads((CACHE/"mal_registry.json").read_text(encoding="utf-8")):
        sp=m[1]+" "+m[2]; coverage["malddaba"].add(sp)
        if not usable_site(m[6]):continue
        for r in json.loads((CACHE/("mal-"+m[13]+".json")).read_bytes()):
            try: a,b,s=map(float,(r["start_age"],r["end_age"],r["mean_parameter"]))
            except (TypeError,ValueError):continue
            if abs(b-a-1)<1e-8 and 0<=s<=1:
                groups[sp,m[3],m[4]][m[5]+": "+m[6]][round(a,5)].append(s)
    for (sp,sub,sex),sites in groups.items():
        schedules={k:{a:mean(v) for a,v in site.items()} for k,site in sites.items()}
        for site,target in schedules.items():
            env="sex "+sex+(" / "+sub if sub else "")
            origin=min(target)
            s=1.
            for k in range(5):
                if origin+k not in target: break
                s*=target[origin+k]
                reference("malddaba",sp,env+" / "+site,origin,k+1,"years since stated age",s,1)
            shared=[a for a in target if any(a in d for n,d in schedules.items() if n!=site)]
            if not shared:continue
            a=min(shared)
            # Fixed donor set over each complete curve. Use the longest common window available.
            for length in range(5,0,-1):
                ages=[a+k for k in range(length)]
                ds=[n for n,d in schedules.items() if n!=site and all(j in d for j in ages)]
                if ds and all(j in target for j in ages):break
            for h in range(1,length+1):
                ages=[a+k for k in range(h)]
                add("malddaba",sp,env,site,ds,a,h,"years since stated age",mean(math.prod(schedules[n][j] for j in ages) for n in ds),math.prod(target[j] for j in ages))

def atlas():
    refs_by=defaultdict(lambda:defaultdict(list)); folds=defaultdict(lambda:defaultdict(list))
    metadata={(db,r["MatrixID"]):r for db in ("plant","animal") for r in read(ROOT/f"work/g7src/{db}m.csv")}
    for r in read(ROOT/"outputs/atlas/matrices.csv"):
        if not (r["named"]=="True" and r["status"]=="ok" and r["ProjectionInterval"] in ("1","1.0") and r["MatrixSeasonal"]=="No"):continue
        key=(r["species"],r["study"],r["MatrixTreatment"],r["MatrixCaptivity"],r["start"],r["dim"],r["starts"],r["db"])
        coverage["matrix / "+r["db"]].add(r["species"])
        s=1.; curve=[]
        for j in range(5):
            s*=max(0.,min(1.,1-float(r["q"+str(j)])/100));curve.append(s)
        assert abs(s-float(r["S5"]))<1e-8
        site=" ".join(r["MatrixPopulation"].lower().split())
        refs_by[key][site].append(curve)
        meta=metadata[r["db"],r["id"]]
        if (r["MatrixComposite"]=="Individual" and usable_site(site) and not re.fullmatch(r"[\d\s/–—-]+",site)
            and r["study"] and r["MatrixCaptivity"] and r["MatrixTreatment"] and meta["Lat"] and meta["Lon"]
            and float(meta["NumberPopulations"] or 0)>=2 and meta["Ecoregion"] and meta["StudiedSex"]):
            lat,lon=round(float(meta["Lat"]),3),round(float(meta["Lon"]),3)
            if not (math.isfinite(lat) and math.isfinite(lon) and -90<=lat<=90 and -180<=lon<=180): continue
            fold_key=key[:2]+(key[2]+" / "+meta["Ecoregion"]+" / sex "+meta["StudiedSex"],)+key[3:]
            folds[fold_key][f"{lat:.3f}, {lon:.3f}"].append(curve)
    for blocks,verify in [(refs_by,False),(folds,True)]:
        for (sp,study,tr,cap,start,dim,starts,kingdom),sites in blocks.items():
            agg={site:list(map(mean,zip(*values))) for site,values in sites.items()}
            env=f"{study} / {tr} / {cap} / stages {dim} / start {start} ({starts})"
            src="matrix / "+kingdom
            if not verify:
                for j in range(5):reference(src,sp,env,start,j+1,"years from stage mixture",mean(v[j] for v in agg.values()),len(agg))
            elif len(agg)>1:
                for site,tar in agg.items():
                    ds=[k for k in agg if k!=site]
                    for j in range(5):
                        add(src,sp,env,site,ds,start,j+1,"years from stage mixture",mean(agg[k][j] for k in ds),tar[j])

if __name__=="__main__":
    for fn in (duke,citp,sabah,malddaba,fia,atlas): fn()
    save("predictions.csv",rows);save("reference_only_or_pooled.csv",refs)
    summary=[]
    for src,names in coverage.items():
        grouped=defaultdict(list)
        for r in rows:
            if r["source"]==src:grouped[r["species"]].append(r)
        for sp in sorted(names):
            rr=grouped.get(sp,[])
            summary.append(dict(source=src,species=sp,heldout_points=len(rr),target_groups=len({(r["setting"],r["target"]) for r in rr}),mean_error_pp=mean(r["error_pp"] for r in rr) if rr else "",
                        within_5pp=sum(r["error_pp"]<=5 for r in rr),reference_rows=sum(r["source"]==src and r["species"]==sp for r in refs)))
        print(src,"screened",len(names),"evaluated",len(grouped),"points",sum(map(len,grouped.values())),"species MAE",round(mean(mean(r["error_pp"] for r in rr) for rr in grouped.values()),2) if grouped else None)
    save("species.csv",summary)
