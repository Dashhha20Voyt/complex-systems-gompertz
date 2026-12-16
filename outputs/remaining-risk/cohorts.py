"""Rebuild one row per sampled plot, species and age band, plus mouse landmarks."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
FIA = ROOT / "work/g7src"
CLIMATE = ROOT / "work/onset-cause"
COLS = ["unit", "species", "environment", "age", "arm", "certain_dead", "possible_dead",
        "focus_lo", "focus_hi", "other_lo", "other_hi"]


def key(value):
    return int.from_bytes(hashlib.sha256(str(value).encode()).digest()[:8], "big")


def arm(identifier):
    return "ABV"[key("remaining-risk-v1|" + identifier) % 3]


def climate_info():
    counties = pd.read_csv(CLIMATE/"county-to-climdivs.txt", sep=r"\s+", skiprows=3, dtype=str)
    cross = counties.set_index("POSTAL_FIPS_ID").CLIMDIV_ID.to_dict()
    values = {}
    for line in (CLIMATE/"climdiv-pdsidv-v1.0.0-20261207").read_text().splitlines():
        fields = line.split()
        if len(fields) == 13:
            year = int(fields[0][-4:])
            if year >= 2000:
                for month, value in enumerate(fields[1:]):
                    if float(value) > -90:
                        values[fields[0][:4], year*12+month] = float(value)
    return cross, values


def forest(state, cross, climate):
    pf = "CN PREV_PLT_CN STATECD UNITCD COUNTYCD PLOT MEASYEAR MEASMON MEASDAY PLOT_STATUS_CD".split()
    plots = pd.read_csv(FIA/f"{state}_PLOT.zip", usecols=pf, dtype={"CN":str,"PREV_PLT_CN":str})
    plots = plots[plots.PLOT_STATUS_CD.eq(1)].copy()
    plots["date"] = pd.to_datetime(dict(year=plots.MEASYEAR, month=plots.MEASMON,
                                       day=plots.MEASDAY), errors="coerce")
    plots = plots[plots.date.notna() & plots.MEASYEAR.ge(2000)]
    plots["unit"] = plots[["STATECD","UNITCD","COUNTYCD","PLOT"]].astype(str).agg("-".join, axis=1)
    follow = plots[~plots.PREV_PLT_CN.duplicated(keep=False) & plots.PREV_PLT_CN.notna()]
    pairs = plots.merge(follow[["CN","PREV_PLT_CN","unit","date"]], left_on=["CN","unit"],
                        right_on=["PREV_PLT_CN","unit"], suffixes=("","2"), validate="1:1")
    pairs = pairs[(pairs.date2-pairs.date).dt.days.ge(365)].copy()
    pairs["division"] = (pairs.STATECD.astype(str).str.zfill(2)+pairs.COUNTYCD.astype(str).str.zfill(3)).map(cross)
    def drought(row):
        begin = row.date.year*12+row.date.month-1
        vals = [climate.get((row.division,m),np.nan) for m in range(begin,begin+12)]
        if not np.isfinite(vals).all():
            return None
        return "dry" if (np.asarray(vals)<=-2).sum()>=3 else "ordinary"
    pairs["weather"] = [drought(row) for row in pairs.itertuples()]
    pairs = pairs.dropna(subset=["weather"]).sort_values(["date","CN"]).drop_duplicates("unit")
    columns = "CN PLT_CN PREV_TRE_CN SPCD STATUSCD BHAGE MORTYR AGENTCD".split()
    block = pd.read_csv(FIA/f"{state}_TREE.zip", usecols=columns, dtype={k:str for k in columns[:3]})
    frames = block[block.SPCD.isin([108,202])]
    roots = frames[frames.STATUSCD.eq(1) & frames.BHAGE.between(20,149)].merge(
        pairs[["CN","CN2","unit","date","date2","weather"]].rename(columns={"CN":"PLT_CN"}),
        on="PLT_CN", validate="m:1")
    roots["age"] = np.select([roots.BHAGE.lt(50),roots.BHAGE.lt(100)],[0,1], default=2)
    roots["rank"] = roots.CN.map(lambda x:key("remaining-tree|"+x))
    roots = roots.sort_values(["rank","CN"]).drop_duplicates(["unit","SPCD","age"])
    nxt = frames[frames.PREV_TRE_CN.notna() & ~frames.PREV_TRE_CN.duplicated(keep=False)]
    d = roots.merge(nxt[["PREV_TRE_CN","PLT_CN","SPCD","STATUSCD","MORTYR","AGENTCD"]],
                    left_on=["CN","CN2","SPCD"], right_on=["PREV_TRE_CN","PLT_CN","SPCD"], how="left",
                    suffixes=("","_next"), validate="1:1")
    end = d.date+pd.Timedelta(days=365)
    year = d.MORTYR_next
    valid = year.between(d.date.dt.year, d.date2.dt.year)
    y = year.where(valid,2000).astype(int).astype(str)
    # Death is possible on dates strictly after the live measurement, through day 365 inclusive.
    earliest = pd.concat([pd.to_datetime(y+"-01-01"),d.date+pd.Timedelta(days=1)],axis=1).max(axis=1)
    latest = pd.concat([pd.to_datetime(y+"-12-31"),d.date2],axis=1).min(axis=1)
    valid &= earliest.le(latest)
    dead, alive = d.STATUSCD_next.eq(2), d.STATUSCD_next.eq(1)
    d["certain_dead"] = dead & ((valid & latest.le(end)) | d.date2.le(end))
    d["possible_dead"] = ~alive & ~(dead & valid & earliest.gt(end))
    code = d.AGENTCD_next
    focus = dead & code.between(40,49)
    other = dead & (code.between(10,39) | code.between(50,69) | code.between(80,89))
    d["focus_lo"] = d.certain_dead & focus
    d["focus_hi"] = d.possible_dead & ~other
    d["other_lo"] = d.certain_dead & other
    d["other_hi"] = d.possible_dead & ~focus
    d["species"] = d.SPCD.map({108:"Pinus contorta",202:"Pseudotsuga menziesii"})
    d["environment"] = state + "/" + d.weather
    d["arm"] = d.unit.map(arm)
    return d[COLS]


def mice():
    d = pd.read_csv(OUT/"hoel.csv")
    assert len(d)==181 and d.id.is_unique and set(d.outcome)=={"thymic lymphoma","reticulum cell sarcoma","other"}
    frames = []
    for i, t in enumerate([180,360,540]):
        b = d[d.days.gt(t)].copy()
        b["age"] = i
        b["unit"] = "Hoel-" + b.id.astype(str)
        b["species"] = "Mus musculus"
        b["environment"] = b.trt
        b["arm"] = b.unit.map(arm)
        b["certain_dead"] = b["possible_dead"] = b.days.le(t+365)
        b["focus_lo"] = b["focus_hi"] = b.certain_dead & b.outcome.eq("thymic lymphoma")
        b["other_lo"] = b["other_hi"] = b.certain_dead & b.outcome.ne("thymic lymphoma")
        frames.append(b[COLS])
    return pd.concat(frames,ignore_index=True)


if __name__=="__main__":
    c, v = climate_info()
    data = pd.concat([mice(),forest("ID",c,v),forest("MT",c,v)], ignore_index=True)
    assert data.groupby("unit").arm.nunique().max()==1
    assert not data.duplicated(["unit","species","environment","age"]).any()
    assert (data.focus_lo.astype(int)+data.other_lo.astype(int) <= data.certain_dead.astype(int)).all()
    assert all((data[l]<=data[h]).all() for l,h in [("focus_lo","focus_hi"),("other_lo","other_hi"),("certain_dead","possible_dead")])
    for c in COLS[5:]:
        data[c] = data[c].astype(int)
    data.to_csv(OUT/"cohorts.csv.gz",index=False)
    print(data.groupby(["species","environment","age"]).size().unstack().to_string())
