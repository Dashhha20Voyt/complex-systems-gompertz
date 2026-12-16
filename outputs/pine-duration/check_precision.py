"""Verify precision and prospective power for independent groups of equal size."""

from math import asin, ceil, sqrt
from statistics import NormalDist

import numpy as np
from scipy.stats import binom, hypergeom


def wilson_interval(successes, total, z):
    p = successes / total
    scale = 1 + z**2 / total
    center = (p + z**2 / (2 * total)) / scale
    half_width = z * sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / scale
    return center - half_width, center + half_width


def fisher_power(n, p1, p2, alpha):
    counts = np.arange(n + 1)
    a, b = counts[:, None], counts[None, :]
    # Equal arm sizes make the conditional null distribution symmetric.
    # Outside the rejection region a doubled tail may exceed 1.
    doubled_tail = 2 * hypergeom.cdf(np.minimum(a, b), 2 * n, a + b, n)
    joint = binom.pmf(counts, n, p1)[:, None] * binom.pmf(counts, n, p2)[None, :]
    return joint[doubled_tail <= alpha + 1e-12].sum()


def main():
    alpha, target = 0.05, 0.80
    z = NormalDist().inv_cdf(1 - alpha / 2)
    print("9/12, 95% Wilson interval:", wilson_interval(9, 12, z))
    for p2 in (0.45, 0.50, 0.25, 0.40):
        p1 = 0.75
        h = 2 * (asin(sqrt(p1)) - asin(sqrt(p2)))
        n_normal = ceil(2 * ((z + NormalDist().inv_cdf(target)) / h) ** 2)
        n_exact = next(n for n in range(2, 201) if fisher_power(n, p1, p2, alpha) >= target)
        print(f"{p1:.0%} vs {p2:.0%}: approximation {n_normal}, "
              f"first Fisher n reaching 80% {n_exact}, power at n=12 {fisher_power(12, p1, p2, alpha):.1%}")


if __name__ == "__main__":
    main()
