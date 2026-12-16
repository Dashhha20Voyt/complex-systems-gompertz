# Methods and reproduction

## What can be run immediately

1. Clone the repository or download its source ZIP. Run commands from its root unless a study protocol says otherwise.
2. With Python 3.10 or later, run **python scripts/verify_results.py**. No packages or downloads are required. The script recomputes the mathematical examples; for empirical slides it reads deposited tables and checks the specified rows against the values reported to the audience.
3. Open **docs/report.html** in a browser to change the wiring, allocation of repair, regime and species. The black dot on the phase diagram represents a parameter choice. Switches in circuit diagrams represent component failures. The species comparison retains its original age origins and environments.

## Mathematical examples

**Series of redundant blocks.** Let each copy initially operate with probability v, then fail independently at a constant rate λ. A block operates with probability q(t)=1−[1−v exp(−λt)]ᵐ. Conditional on the system being alive at entry, S(t)=[q(t)/q(0)]ᴮ. The simple case v=1 gives a young-age power law for independent intact copies and a late hazard approaching Bλ.

**Repair allocation.** A state records live copies in the three indispensable blocks. The living state space has 3³=27 states. For a block with n working copies, the downward rate is 0.16n. Loss from n=1 is fatal. A total repair rate of 0.8 is shared among damaged blocks or among blocks tied for the smallest remaining count. The report uses matrix exponentiation; the portable check computes the same probabilities through uniformization, with dominating rate 2.5. The analytical no-repair check is independent of both numerical schemes.

**Phase sketch.** x′=s+(β−δ−γ)x describes damage input, propagation, repair and healthy growth dilution. The biological closure h=νxᵏ is explicit. With s=0 and positive initial burden and propagation surplus, mortality is exactly Gompertz in this reduced model. With positive influx and a propagation surplus, exponential dominance can create an approximately Gompertzian interval. With balanced rates and zero initial burden, linear burden produces Weibull survival of shape k+1. Negative surplus gives convergence to an equilibrium and the starting burden sets the initial direction. Extending rare-loss kinetics to very high burden is an additional assumption.

**Selection of survivors.** The current hazard is the survivor-weighted mean of lethal exit rates. Consequently a declining population hazard can reflect changing survivor composition, even without improvement within any individual. The three-switch example in slide 13 supplies a different limitation: equality of marginal and pairwise risks does not determine the lethal joint outcome.

## Refit an empirical study

The [study directory](studies.md) maps each analysis to its native folder. Begin with the study-specific protocol or README and retrieve any missing input from the original provider. The input paths, versions or hashes recorded by the authors vary by study. Some historical run and rendering scripts contain workstation-specific conventions. The small headline verifier above is portable. The historical archive has not been rerun end-to-end on a clean machine for this release.

For example, obtain **20.04.17.panel.longswitch.csv** from the [published fly dataset](https://zenodo.org/records/4976567). Verify its SHA-256 is **6b86834205297905423a2bfcadfa0ec4ee8b95d3a343fe3ded3aabfc58d9a0f9**. In a working copy, with NumPy and pandas available, run **python outputs/diet-switch-clock/test.py PATH_TO_CSV**. This recomputes the study’s forecast tables from the observed counts. Check the [study notes](../outputs/diet-switch-clock/result.ru.txt) for how the controls and held-out cages are defined.

For theory, see [the first-passage Lean package](../outputs/lean-fpt/) and the [formalization collection](../outputs/gompertz-full-lean-2026-12-02/). Use the toolchain recorded by the individual package. Formal proofs establish mathematical implications under their hypotheses. The biological transfer tests are separate empirical calculations.

## Interpreting numbers

- **Forecast** means calculated under the source-data restriction named in the protocol. Some baseline curves use deaths from other cohorts or donor species. Only tests that withheld all target-species deaths are described as such.
- **Observed** can be a Kaplan–Meier estimate, a census fraction, digitized trajectory continuation or a fixed-window event count. The slide-evidence guide states which one.
- **Time** can be age from birth, years since cohort entry, days since diet change, time after movement loss, or cell divisions. An unknown germination age is never inferred merely from time after the second census.
- **Effect and error** use percentage points for absolute differences in probabilities. An age slope, a risk ratio and a Brier score have different units.
- **Environments** such as laboratory, food, calendar period, scanner, field plot or captivity remain part of the relevant comparison. Residual differences between environments limit attribution.

## File inventory and source rights

The table dictionary lists columns in the original order; study protocols define local variables and denominators. Source-register entries are locators extracted from scripts and reports, including studies screened during the project. Inclusion in that register does not certify replication, license or relevance to a particular slide. Use the curated slide guide for evidence supporting public claims.

The release redistributes project calculations and documented results. Original papers, third-party raw files and participant-level datasets remain available on the terms set by their providers. Historical caches and duplicate rendered packages are inventoried separately from the release materials.
