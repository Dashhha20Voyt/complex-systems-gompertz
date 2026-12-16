"""Verify age contrasts from published aggregates. Python 3 and SciPy."""
import csv
from pathlib import Path

from scipy.stats import binomtest, fisher_exact


with Path(__file__).with_name("evidence.csv").open(encoding="utf-8", newline="") as stream:
    rows = list(csv.DictReader(stream))


def select(study, endpoint, group=None):
    return [r for r in rows if r["study"] == study and r["endpoint"] == endpoint
            and (group is None or r["group"] == group)]


def event_count(row):
    deaths, size = map(int, row["value"].split("/"))
    assert 0 <= deaths <= size
    return deaths, size


for donor in ("donor 3 months", "donor 18 months"):
    strata = sorted(select("Pascher 2003", "recipient deaths / at risk", donor),
                    key=lambda r: int(r["recipient_age"]))
    (young, ny), (old, no) = map(event_count, strata)
    test = fisher_exact([[old, no-old], [young, ny-young]])
    print(f"{donor}: old-young death risk {(old/no-young/ny)*100:+.1f} pp; Fisher two-sided {test.pvalue:.3f}")

intact = select("Cargill 2003", "alive", "intact")
for before, after in zip(intact, intact[1:]):
    n = int(before["value"])
    deaths = n-int(after["value"])
    interval = binomtest(deaths, n).proportion_ci(confidence_level=0.95)
    print(f'Intact mice {before["horizon"]} -> {after["horizon"]}: {deaths}/{n}, '
          f'exact 95% interval [{interval.low:.3%}, {interval.high:.3%}]')

tx, control = map(event_count, select("Cargill 2003", "recipient deaths / at risk"))
print(f'Mice: 300-day death risk difference {(tx[0]/tx[1]-control[0]/control[1])*100:.1f} pp')

field = select("Nguyen 2014", "survival after outplanting")
risks = {int(r["recipient_age"]): 100-float(r["value"]) for r in field}
for age, risk in risks.items():
    print(f"Luffa {age} d: observed 28-day field mortality {risk:.2f}%; "
          f"incompatibility-attributed mortality between 0 and {risk:.2f}%")
print(f"24 vs 14 d: incompatibility-attributed risk difference could range "
      f"from {-risks[14]:.2f} to {risks[24]:.2f} pp (published rounded means)")
