"""Reproduce the two checks in the 14 December 2026 discussion.

All empirical inputs are published species summaries, not individual records.
Source: Cagan et al. 2022, doi:10.1038/s41586-022-04618-z, Table 1, Fig. 3
and Methods. Rates below are rounded as in the main text (human from Table 1).
L80 is the age by which 80% of those attaining adulthood have died.
The three-branch model is a mathematical example, not an empirical dataset.
Run: python check.py. Requires only the standard library.
"""
import math
from fractions import Fraction
from itertools import combinations, product


def check_clock():
    donor_rate, donor_age = 99, 24  # giraffe
    scale = donor_rate * donor_age
    for species, rate, age in [("Naked mole-rat", 93, 25), ("Human", 47.12, 83.7)]:
        predicted = scale / rate
        print(f"{species}: predicted {predicted:.2f} y, observed {age} y,"
              f" difference {predicted - age:+.2f} y")
    # For L=B/r, the worst fold error is at least sqrt(max(rL)/min(rL)).
    # Only the published species-summary range is used. It is not a CI.
    print("Lower bound on worst fold error (single constant, published sample):",
          round(math.sqrt(5378.73 / 1828.08), 4))


def check_three_modules():
    # At every interval start both reserve modules and the primary are up.
    # Isolated or double outages resolve before the next interval. Total
    # outage causes death; there are no other causes and environment is fixed.
    single = Fraction(1, 10)
    pair = single ** 2
    for name, direction in [("rising", 1), ("flat", 0), ("falling", -1)]:
        survival = Fraction(1)
        risks = []
        for age in range(10):
            triple = Fraction(5, 1000) + direction * Fraction(3, 1000) * (
                1 - Fraction(1, 2) ** age)
            # Each mask has the probability for its own number of outages.
            weight = [1 - 3 * single + 3 * pair - triple,
                      single - 2 * pair + triple, pair - triple, triple]
            distribution = {mask: weight[sum(mask)] for mask in product((0, 1), repeat=3)}
            assert min(distribution.values()) >= 0 and sum(distribution.values()) == 1
            for size, expected in [(1, single), (2, pair), (3, triple)]:
                for indices in combinations(range(3), size):
                    observed = sum(w for mask, w in distribution.items()
                                   if all(mask[i] for i in indices))
                    assert observed == expected
            risks.append(triple)
            survival *= 1 - triple
        for previous, current in zip(risks, risks[1:]):
            assert (current > previous) - (current < previous) == direction
        print(f"{name}: q(0)={float(risks[0]):.5f}, q(3)={float(risks[3]):.5f},"
              f" S(10)={float(survival):.5f}")


if __name__ == "__main__":
    check_clock()
    check_three_modules()
