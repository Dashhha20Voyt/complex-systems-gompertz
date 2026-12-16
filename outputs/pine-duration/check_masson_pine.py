"""Check support for a held-out duration contrast using published group data.

Duan et al. (2023), doi:10.1111/pce.14639, Methods 2.1, Results 3.1,
Fig. S8: PLC targets, dates, n=12 at each endpoint, and day-15 rates.
Forests 14, 2320, doi:10.3390/f14122320, Methods 2.1 and Discussion:
another batch reached PLC85 about 10 days after PLC50. No rewatering arm.
The times are summaries of different seedlings sampled during drying.
They must not be assigned to individual seedlings with recovery outcomes.
"""

from dataclasses import dataclass
from itertools import combinations


@dataclass(frozen=True)
class PublishedGroup:
    experiment: str
    environment: str
    target_plc: int
    days_since_group_plc50: int
    dead_day_15: int | None
    assessed_day_15: int | None


def main():
    day_first_at_50 = 50
    groups = [
        PublishedGroup("Duan", "polytunnel", plc, day - day_first_at_50, dead, 12)
        for plc, day, dead in [(50, 50, 0), (85, 75, 9), (100, 80, 12)]
    ]
    groups.append(PublishedGroup("Forests", "heated_room", 85, 10, None, None))
    for group in groups:
        outcome = "unobserved"
        if group.assessed_day_15 is not None:
            outcome = f"{group.dead_day_15}/{group.assessed_day_15}"
        print(group.experiment, group.target_plc, group.days_since_group_plc50, outcome)

    crossed = [
        (a, b) for a, b in combinations(groups, 2)
        if a.experiment != b.experiment
        and a.target_plc == b.target_plc
        and a.days_since_group_plc50 != b.days_since_group_plc50
    ]
    observed = [(a, b) for a, b in crossed
                if a.assessed_day_15 is not None and b.assessed_day_15 is not None]
    same_environment = [(a, b) for a, b in observed if a.environment == b.environment]
    print("Different durations at equal target PLC, across experiments:", len(crossed))
    print("With day-15 outcomes on both sides:", len(observed))
    print("Also observed within a common environment:", len(same_environment))


if __name__ == "__main__":
    main()
