"""Reproduce the sample bounds, without model fitting. Python 3, standard library."""
import csv
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, rows):
    with (ROOT / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def recover_count(percent, n):
    # Published rates have one decimal place, including ties rounded upwards.
    matches = [i for i in range(n + 1)
               if abs(Fraction(100 * i, n) - Fraction(percent)) <= Fraction(1, 20)]
    if len(matches) != 1:
        raise ValueError((n, percent, matches))
    return matches[0]


def oak_bounds(n, first, second, third):
    # "Root death" here means death of the ENTIRE connected rooting system.
    # A counted living shoot rules it out at that visit. Nothing follows from a zero.
    missing_shoot = n - third
    smallest_overlap = max(0, first + second - n)
    largest_overlap = min(first, second)
    low, high = [], []
    for persistent in range(smallest_overlap, largest_overlap + 1):
        lost = first - persistent
        if lost and persistent:
            low.append(-Fraction(min(persistent, missing_shoot), persistent))
            high.append(Fraction(min(lost, missing_shoot), lost))
    return dict(loss_min=first-largest_overlap, loss_max=first-smallest_overlap,
                death_min=0, death_max=missing_shoot,
                risk_diff_min=str(min(low)) if low else "",
                risk_diff_max=str(max(high)) if high else "")


def main():
    sites = []
    for row in read("saitama.csv"):
        if not row["pct3"]:
            continue
        n = int(row["n"])
        first, second, third = [recover_count(row[f"pct{i}"], n) for i in (1, 2, 3)]
        sites.append(dict(stand=row["stand"], stand_age=row["age"], elevation_m=row["elevation"],
                          slope_deg=row["slope"], n=n, first=first, second=second, third=third,
                          **oak_bounds(n, first, second, third)))
    save("saitama_bounds.csv", sites)
    print("Saitama totals:", {key: sum(row[key] for row in sites)
                              for key in ("n", "first", "second", "third",
                                          "loss_min", "loss_max", "death_max")})

    tama = read("tama.csv")  # All 11 of the 30 stumps observed to sprout.
    groups = []
    for state in ("lost", "persistent"):
        subset = [row for row in tama if (
            bool(row["last_shoot_loss"]) and row["last_shoot_loss"] <= "2011-11"
        ) == (state == "lost")]
        later = sum(int(row["surviving_shoots_final"]) > 0 for row in subset)
        groups.append(dict(shoot_status_autumn_2011=state, n=len(subset), positive_final=later,
                           root_death_min=0, root_death_max=len(subset)-later))
    save("tama_bounds.csv", groups)
    lost, persistent = groups
    lower = -Fraction(persistent["root_death_max"], persistent["n"])
    upper = Fraction(lost["root_death_max"], lost["n"])
    print("Tama by group:", groups, "root-death risk difference:", lower, upper)

    stands = read("quebec.csv")
    for soil in ("sand", "clay", "all"):
        selected = [s for s in stands if soil == "all" or s["soil"] == soil]
        confirmed = sum(int(s["grafted_to_live_tree"]) for s in selected)
        total = sum(int(s["dead_stems"]) for s in selected)
        with_grafts = sum(int(s["grafted_to_live_tree"]) > 0 for s in selected)
        print("Quebec", soil, "confirmed living roots at least", confirmed, "/", total,
              "across plots with cases", with_grafts, "/", len(selected))


if __name__ == "__main__":
    main()
