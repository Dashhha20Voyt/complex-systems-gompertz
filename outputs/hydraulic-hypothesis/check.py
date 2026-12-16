"""Reproduce the exact-name overlap, hydraulic measurements and annual counts.

Run with Python and pandas from the project checkout. The input archives are
the Powers et al. Dryad deposit (10.5061/dryad.2rbnzs7jp) and the ForestPlots
data package accompanying Tavares et al. (10.1038/s41586-023-05971-3).
"""

from pathlib import Path
from zipfile import ZipFile

import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "work" / "g7src"


def read_table(archive, name, columns):
    with ZipFile(DATA / archive) as source:
        paths = [p for p in source.namelist()
                 if Path(p).name == name and "__MACOSX" not in p]
        [path] = paths
        with source.open(path) as table:
            return pd.read_csv(table, usecols=columns, encoding="latin1")


def main():
    costa_rica = "GCB_ACG_Mortality_2020.zip"
    traits = read_table(costa_rica, "traits_database.csv",
                        ["genus", "specific_epithet", "species", "P50_MPa", "TLP_MPa"])
    traits = traits.dropna(subset=["P50_MPa", "TLP_MPa"]).copy()
    traits["name"] = traits.genus.str.strip() + " " + traits.specific_epithet.str.strip()
    amazon = read_table("amazon18.zip", "Hydraulic_traits_dataset_TAVARES_et_al_2023.csv",
                        ["Site", "Species", "p50", "p88", "Psi_min"])
    amazon = amazon.dropna(subset=["p50", "p88", "Psi_min"]).drop_duplicates()
    matches = traits.merge(amazon, left_on="name", right_on="Species", validate="1:m")
    [code] = matches.species.unique()  # Selection uses only physiological measurements.
    print(matches[["name", "P50_MPa", "TLP_MPa", "Site", "p50", "p88", "Psi_min"]]
          .to_string(index=False))

    counts = read_table(costa_rica, "Species_mortality2009_2017.csv",
                        ["species", "year", "n", "n_dead", "mrate"])
    annual = counts.loc[counts.species.eq(code)].sort_values("year").copy()
    assert annual.year.is_unique and list(annual.year) == list(range(2009, 2018))
    assert ((annual.n_dead / annual.n - annual.mrate).abs() < 1e-10).all()
    annual["observed_percent"] = 100 * annual.n_dead / annual.n
    print(annual[["year", "n_dead", "n", "observed_percent"]].to_string(index=False))


if __name__ == "__main__":
    main()
