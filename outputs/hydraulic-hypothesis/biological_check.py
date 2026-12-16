"""Reproduce the contrasts from published aggregates, without fitting a model.

Negreros-Castillo et al., Tables I-II, doi:10.19182/bft2018.337.a31628
Seldon et al., Table 1, doi:10.46429/jaupr.v105i2.20073
Hammond et al., Results and Fig. 2, doi:10.1111/nph.15922
Duan et al., Methods, Results section 3.3 and Fig. S8, doi:10.1111/pce.14639
Sukendro et al., Methods and Fig. 1, https://journal.ipb.ac.id/jsilvik/article/view/48115
"""

from fractions import Fraction

from scipy.stats import binomtest


def mahogany_census():
    # Same sowing cohort. Age is in months since sowing.
    live = {11: 212, 23: 139, 45: 120, 58: 109}
    early = Fraction(live[11] - live[23], live[11])
    # No census at 57 months. In a closed cohort the deaths in 45-57
    # are a subset of those in 45-58. No constant-hazard assumption.
    late_upper = Fraction(live[45] - live[58], live[45])
    print(f"All fields, two 12-month risks: {early:.2%} and 0 to {late_upper:.2%}")

    # SBA1 deviated from the field protocol. Its counts at 23 and 45 months
    # were not tabulated separately. Enumerate permissible monotone counts
    # rather than making up the distribution of deaths across fields.
    early_bounds, late_bounds = [], []
    for bad23 in range(8, 41):
        for bad45 in range(8, bad23 + 1):
            other = [212 - 40, 139 - bad23, 120 - bad45, 109 - 8]
            if other != sorted(other, reverse=True):
                continue
            early_bounds.append(Fraction(other[0] - other[1], other[0]))
            late_bounds.append(Fraction(other[2] - other[3], other[2]))
    print("SBA2+SBA3, 11-23 months (bounds):",
          f"{min(early_bounds):.2%} to {max(early_bounds):.2%}")
    print("SBA2+SBA3, 45-57 months (bounds):", f"0 to {max(late_bounds):.2%}")


def experiments():
    # Seldon: water supplied relative to evaporative demand, deaths by day 60.
    mahogany = [(1.0, 0), (0.75, 0), (0.5, 0), (0.25, 2), (0.125, 5)]
    for water, dead in mahogany:
        print(f"Mahogany, water fraction {water:g}: {dead}/5 died")

    # Sukendro: three replicate units of three plants in each age-by-delay cell.
    # Report the age groups with identical weighting of the 0-, 3-, 6-day arms.
    for age, deaths in [(4.5, (0, 0, 0)), (5.0, (0, 1, 0)), (5.5, (0, 0, 0))]:
        print(f"Mahogany at {age:g} months: {sum(deaths)}/27 died in 8 weeks")

    # Source study's fitted LD50 for P. taeda; no parameters estimated on
    # P. massoniana. This compares group means and different follow-up times.
    reference_ld50 = 80.2
    masson_pine = [(50, 0), (85, 9), (100, 12)]
    for conductivity_loss, dead in masson_pine:
        total = 12
        interval = binomtest(dead, total).proportion_ci(method="exact")
        prediction = "above 50%" if conductivity_loss > reference_ld50 else "below 50%"
        print(f"Masson pine, PLC {conductivity_loss}%, expected {prediction}, "
              f"observed {dead}/{total}, marginal 95% binomial CI "
              f"{interval.low:.1%} to {interval.high:.1%}")


if __name__ == "__main__":
    mahogany_census()
    experiments()
