"""Read the individual-level source records, preserving environments and censoring."""
from pathlib import Path
import sys
import zipfile
import pandas as pd

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
RAW = ROOT / "work/phase-ceilings"


def main():
    import openpyxl
    data = []
    for file in sorted(RAW.glob("Lifespan_C*.xlsx")):
        book = openpyxl.load_workbook(file, read_only=True, data_only=True)
        rows = book.active.values
        columns = [str(c).lower() for c in next(rows)]
        frame = pd.DataFrame(rows, columns=columns).rename(columns={"age(days)": "age"})
        book.close()
        frame = frame[frame["group"].str.lower().str.strip().eq("control")].copy()
        assert frame.population.unique().tolist() == ["UM-HET3"]
        assert frame.dead.isin([0,1]).all() and frame.age.gt(0).all()
        data.append(frame[["id","site","sex","cohort","dead","age"]])
    mice = pd.concat(data, ignore_index=True)
    assert mice.cohort.nunique() == 13 and not mice.duplicated(["site","cohort","id"]).any()
    mice.rename(columns={"cohort":"cluster","dead":"event","age":"time"}).to_csv(OUT/"itp.csv.gz",index=False)
    with zipfile.ZipFile(RAW/"citp_all_lifespan.zip") as archive:
        worm = pd.read_csv(archive.open("citp_all_lifespan.csv"), low_memory=False,
            usecols=["Strain","Species","Condition","Lab","Compound","Dead","Censor","DeathAge",
                     "experiment_id","death_id","plate_id","dataset_name","experiment_type","StartDate"])
    worm = worm.query("Strain=='N2' and Species=='C. elegans' and Condition=='standard' and Compound=='untreated'").copy()
    automatic=worm[worm.dataset_name.eq("ALM_baseline")].copy()
    assert automatic.death_id.is_unique and (automatic.Dead+automatic.Censor).eq(1).all()
    automatic.rename(columns={"Lab":"site","Dead":"event","DeathAge":"time","StartDate":"cluster"}).to_csv(OUT/"citp_automated.csv.gz",index=False)
    worm=worm.query("dataset_name=='NatureComm_manual_baseline' and experiment_type=='manual survival'")
    assert worm.death_id.is_unique and (worm.Dead + worm.Censor).eq(1).all()
    assert worm.DeathAge.notna().all()
    worm.rename(columns={"Lab":"site","Dead":"event","DeathAge":"time","StartDate":"cluster"}).to_csv(OUT/"citp.csv.gz",index=False)
    d = pd.read_csv(ROOT/"work/drido-stop-test/lifespan.csv")
    d = d.assign(time=d.SurvDays,event=(d.Died & d.COE.ne("Missing (MSG)")).astype(int),site=d.Diet,cluster=d.Cohort)
    d[["MouseID","time","event","site","cluster","Generation"]].to_csv(OUT/"drido.csv.gz",index=False)
    print("ITP",mice.groupby(["site","sex"]).size().to_dict())
    print("CITP",worm.groupby("Lab").agg(n=("Dead","size"),days=("StartDate","nunique"),trials=("experiment_id","nunique")).to_dict())


if __name__ == "__main__":
    main()
