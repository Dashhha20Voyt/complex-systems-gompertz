"""Extract the authored columns from the two eAtlas workbooks. Use Python with openpyxl."""
import csv
import sys
from pathlib import Path
from openpyxl import load_workbook

root = Path(sys.argv[1])
dest = Path(__file__).resolve().parent
for study, indices, source in (
    ("sediment", [3,2,4,9,5,7,8,10,11,6], root/"brunner.xlsx"),
    ("light", [0,1,2,3,5,6,7,8,9], next(root.glob("light_*.xlsx"))),
):
    wb = load_workbook(source, read_only=True, data_only=True)
    it = iter(wb["Experiment"].values)
    next(it)
    hdr = next(it)
    print(study, [hdr[i] for i in indices])
    with (dest/(study+".csv")).open("w", newline="") as out:
        w = csv.writer(out)
        w.writerow(["expt","age","climate","dose","tank","disc","ind","n","alive","tray"])
        for r in it:
            if r[0] is not None:
                w.writerow([r[i] for i in indices] + ([""] if study=="light" else []))
    wb.close()
