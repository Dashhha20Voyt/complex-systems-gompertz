"""Transfer empirical survival between cohorts using published summaries only.

python calculate.py (standard library). Source DOI 10.1084/jem.123.2.239,
Tables I and II. S(t) is the fraction with death time strictly greater than t.
"""
import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent
HORIZON = 168


def load_groups():
    with (BASE / "groups.csv").open(newline="", encoding="utf-8-sig") as src:
        return {(r["environment"], r["role"]):
                (int(r["n"]), float(r["mean_h"]), float(r["min_h"]), float(r["max_h"]))
                for r in csv.DictReader(src)}


def survival_bounds(group, t, tolerance=0.0):
    """Sharp count bounds using the range and the mean rounded to an hour.

    The extrema lie in intervals of half-width tolerance. For each possible
    survivor count intersect each ordered observation's permitted interval
    with (-inf,t] or (t,inf). Endpoints are nondecreasing. All achievable
    sums fill the interval from the sum of lower to the sum of upper bounds,
    respecting strictness at t. Allow both rounding ties for the mean.
    """
    n, mean, first, last = group
    times = [(first - tolerance, last + tolerance)] * n
    times[0] = (first - tolerance, first + tolerance)
    times[-1] = (last - tolerance, last + tolerance)
    min_sum, max_sum = (mean - .5) * n, (mean + .5) * n
    counts = []
    for dead in range(n + 1):
        sum_lo = sum_hi = 0.0
        open_at_lo = False
        for i, (lo, hi) in enumerate(times):
            if i < dead:
                hi = min(hi, t)
            else:
                if hi <= t:
                    break
                open_at_lo |= lo <= t
                lo = max(lo, t)
            if lo > hi:
                break
            sum_lo += lo
            sum_hi += hi
        else:
            if sum_hi >= min_sum and (sum_lo < max_sum or
                                      (sum_lo == max_sum and not open_at_lo)):
                counts.append(n - dead)
    if not counts:
        raise ValueError(f"No feasible sample for {group} at {t}")
    return min(counts) / n, max(counts) / n


def make_curves(groups):
    records = []
    for env in ["GF", "CONV"]:
        prior_mid = 1.0
        for hour in range(HORIZON + 1):
            donor = survival_bounds(groups[env, "donor"], hour)
            validation = survival_bounds(groups[env, "validation"], hour)
            control = survival_bounds(groups[env, "sham"], hour)
            mid = sum(donor) / 2
            assert mid <= prior_mid and control == (1, 1)
            prior_mid = mid
            assert 0 <= donor[0] <= donor[1] <= 1
            assert 0 <= validation[0] <= validation[1] <= 1
            records.append(dict(environment=env, hour=hour, pred_low=donor[0],
                                pred_mid=mid, pred_high=donor[1], obs_low=validation[0],
                                obs_high=validation[1], sham_surv=control[0]))
    return records


def main():
    groups = load_groups()
    records = make_curves(groups)
    with (BASE / "curves.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    for env in ["GF", "CONV"]:
        n = groups[env, "sham"][0]
        print(env, "sham mortality: 0 of", n, "one-sided 95% upper:", 1 - .05 ** (1/n))
        for t in (48, 72, 84, 85, 96, 101, 120, 132, 144, 168):
            for role in ["donor", "validation"]:
                g = groups[env, role]
                bound = survival_bounds(g, t)
                wider = survival_bounds(g, t, .5)
                assert wider[0] <= bound[0] and wider[1] >= bound[1]
                print(env, t, role, bound, "range endpoints +/-0.5 h:", wider)
    for env in ["GF", "CONV"]:
        for role in ["donor", "validation", "sham"]:
            g = groups[env, role]
            assert survival_bounds(g, g[2] - 1) == (1, 1)
            assert survival_bounds(g, g[3]) == (0, 0)
    assert survival_bounds(groups["CONV", "donor"], 85, .5)[0] >= .5
    assert survival_bounds(groups["CONV", "validation"], 85, .5) == (0, 0)


if __name__ == "__main__":
    main()
