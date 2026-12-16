"""Extract outcome-blind physiological inputs from the authors' unchanged RDS."""
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "drido-markers"))
import markers


if __name__ == "__main__":
    wide = markers.source()
    visits = markers.visits(wide, "Frailty", "Frailty")
    visits = visits[visits.measured.between(300, 600)].copy()
    ids = wide[["MouseID", "Diet", "Cohort", "HID"]]
    visits.merge(ids, on="MouseID", validate="many_to_one").sort_values(
        ["MouseID", "measured"]).to_csv(OUT / "visits.csv", index=False)
    print(visits.describe().to_string())
