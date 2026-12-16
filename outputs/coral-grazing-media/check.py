"""Reproduce the out-of-tank test from Neil et al. (2025), doi:10.1007/s00338-024-02612-7.

Usage: python check.py [path-to-repository-zip]. Without a ZIP, fetch the version
below from GitHub. Requires numpy, pandas and (for fetching only) requests.
"""
import io
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
COMMIT = "f64b27482b613cb964362df36a9e6c09e8fdc5f4"
if len(sys.argv) > 1:
    archive = zipfile.ZipFile(sys.argv[1])
else:
    import requests
    response = requests.get(f"https://codeload.github.com/blue-bio/fish_recruit_public/zip/{COMMIT}", timeout=60)
    response.raise_for_status()
    archive = zipfile.ZipFile(io.BytesIO(response.content))
assert archive.comment.decode() == COMMIT


def read(name):
    member, = [s for s in archive.namelist() if s.endswith(f"/data/{name}.csv")]
    data = pd.read_csv(io.BytesIO(archive.read(member)), dtype=str).apply(lambda s: s.str.strip())
    return data.replace({"": np.nan, "na": np.nan, "NA": np.nan})


corals = read("coral_surv")
bites = read("fish_grazing")
scars = read("fish_size")
for frame, fields in [(corals, ["dead_post", "surface_area_pre", "chimera"]),
                      (bites, ["bites"]), (scars, ["area"])]:
    for field in fields:
        frame[field] = pd.to_numeric(frame[field], errors="raise")

# One settler per colony, to separate budding from the fusion of different settlers.
corals = corals.loc[corals.coral_species.isin(["kenti", "millepora"])
                    & corals.recruit_age.isin(["d", "m"]) & (corals.chimera == 0)
                    & corals.dead_post.notna()].copy()
assert corals.dead_post.isin([0, 1]).all() and corals.surface_area_pre.dropna().gt(0).all()
assert not corals.duplicated(["treatment", "treatment_rep", "coral_species", "tile_rep", "recruit_number"]).any()
corals["removed"] = corals.completely_removed.eq("yes").astype(int)
assert (corals.removed <= corals.dead_post).all()
strata = ["treatment", "coral_species", "recruit_age"]
counts = corals.groupby(strata).agg(n=("dead_post", "size"), deaths=("dead_post", "sum"),
                                    recorded_removed=("removed", "sum"))
counts.to_csv(ROOT / "age_environment_counts.csv")

# Each fish has six five-minute clips. Bites are tallied at the tile level.
tile_keys = ["treatment", "treatment_rep", "coral_species", "tile_rep"]
on_tile = bites.loc[bites.coral_species.isin(["kenti", "millepora"])]
assert on_tile.groupby(tile_keys).video.nunique().eq(6).all()
tile_bites = on_tile.groupby(tile_keys).bites.sum().reset_index()
tile_area_mm2 = 2500.0
light_minutes, sample_minutes = 720.0, 30.0
rows = []
testable = corals.loc[corals.treatment.isin(["sfasciatus", "cbinotatus"])]
print("Missing footprint in test tanks:", testable.surface_area_pre.isna().sum(), "of", len(testable))
for (grazer, tank), held in testable.dropna(subset=["surface_area_pre"]).groupby(
        ["treatment", "treatment_rep"]):
    other_bites = tile_bites.loc[(tile_bites.treatment == grazer) & (tile_bites.treatment_rep != tank)]
    other_scars = scars.loc[(scars.treatment == grazer) & (scars.treatment_rep != tank)].dropna(subset=["area"])
    assert other_scars.treatment_rep.nunique() == other_bites.treatment_rep.nunique() == 3
    # Equal weight for each other fish, regardless of how many scars it left.
    fish_scars = [df.area.to_numpy() for _, df in other_scars.groupby("treatment_rep")]
    for (species, age), group in held.groupby(["coral_species", "recruit_age"]):
        sizes = group.surface_area_pre.to_numpy()[:, None]
        centers = np.mean([np.square(np.maximum(0, np.sqrt(a) - np.sqrt(sizes))).mean(axis=1)
                           for a in fish_scars], axis=0)
        # Uniform independent strike centers, circular areas and a fatal hit
        # whenever the entire colony footprint falls within one scar.
        n_bites = other_bites.loc[other_bites.coral_species == species, "bites"].mean() * light_minutes / sample_minutes
        cover = -np.expm1(-n_bites * centers / tile_area_mm2)
        cover_sample_only = -np.expm1(-n_bites * (sample_minutes/light_minutes) * centers / tile_area_mm2)
        baseline = corals.loc[(corals.treatment == "uncleaned") & (corals.coral_species == species)
                              & (corals.recruit_age == age), "dead_post"].mean()
        train = corals.loc[(corals.treatment == grazer) & (corals.treatment_rep != tank)
                           & (corals.coral_species == species) & (corals.recruit_age == age)]
        reference = train.dead_post.mean()
        y = group.dead_post.to_numpy()
        for label, risk in [("geometry_plus_control", 1-(1-baseline)*(1-cover)),
                            ("geometry_30min_no_background", cover_sample_only),
                            ("control_only", np.full(len(y), baseline)),
                            ("other_tanks_same_conditions", np.full(len(y), reference))]:
            rows.append(dict(treatment=grazer, tank=tank, species=species, age=age, model=label,
                             n=len(y), deaths=int(y.sum()), expected=risk.sum(),
                             brier_sum=((risk-y)**2).sum(), observed_removed=int(group.removed.sum())))

scores = pd.DataFrame(rows)
scores.to_csv(ROOT / "heldout_tanks.csv", index=False)
for keys in [["model"], ["model","treatment","age"]]:
    totals = scores.groupby(keys)[["n","deaths","expected","brier_sum"]].sum()
    totals["observed_pct"] = 100*totals.deaths/totals.n
    totals["predicted_pct"] = 100*totals.expected/totals.n
    totals["brier"] = totals.brier_sum/totals.n
    print(totals.round(4).to_string())
