# Complex systems and Gompertz’s law

Can the architecture of an organism, measured while it is alive, predict its survival curve? This archive follows that question from working and failed components through a first-passage calculation to tests on held-out groups and species.

**Main result.** A specified set of lethal combinations and transition rates determines survival. In the cross-species test, early size divided by growth gave a less accurate absolute survival forecast than an environment-matched donor curve, both for 11 tree species and for seven primates. The archive documents positive, negative and uninformative results separately. An independently parameterized biological law for arbitrary species remains open.

### Start here

- [Download the English presentation](https://github.com/Dashhha20Voyt/complex-systems-gompertz/raw/refs/heads/main/presentation/Complex%20systems%20and%20Gompertz%20law%20-%20research%20edition.pptx) · 14 timed slides and five research appendix slides.
- [Download the interactive report](https://github.com/Dashhha20Voyt/complex-systems-gompertz/raw/refs/heads/main/docs/report.html) · save the HTML file and open it locally in a browser. Its circuits, phase diagram, species comparison and 16 study views work offline.
- [Russian speaker guide](docs/speaker-guide-ru.html) · a 10-minute route through both formats.
- [What each slide measures](guide/slide-evidence.md) · endpoint, training/validation relationship, numerical table and original source.
- [Methods and reproducibility](guide/reproduce.md) · equations, units, data access, example commands and verification scope.
- [Full project history in Russian](docs/history-ru.html) · chronological mathematical development, experimental results and the evidence catalog. Download the HTML to use its navigation.
- [Experiment directory](guide/studies.md) · historical study packages and their methods.
- [Table dictionary](tables/table-index.csv) · original column names and the file containing each result. [Archival inventory](tables/archive-manifest.csv) · distribution status of individual files. [Source register](guide/source-register.csv) · source links grouped by study.

### The reliability calculation

For living state i, let uᵢ(t) be the joint probability of being alive and in i. A live-state generator L represents damage, repair and growth. The intensity dᵢ sums transitions from i into the fatal set. For a finite-state Markov model at a specified environment,

**u′ = u[L − diag(d)],    S(t) = Σᵢuᵢ(t),    μ(t) = Σᵢuᵢ(t)dᵢ(t)/S(t).**

The circuit figures show two-terminal connectivity. Parallel switches represent substitutable routes, and indispensable functions are in series. A closed switch conducts. Opening contacts matters only insofar as it removes the final conducting path. The analogy specifies the failure boundary; the transition rates and post-failure delay require biological measurements.

### Reproduce the headline numbers

From the repository root, run **python scripts/verify_results.py** with Python 3.10 or later. This standard-library program independently evolves the 27-state repair model, checks the parity example and reconciles the presentation values against the archived empirical tables. It does not retrain empirical models or rerun every historical Lean or data-analysis job.

### What is distributed

The study directories preserve the project’s analysis scripts, available formalizations, result tables and methodological records. The three compact JSON exports in [tables](tables/) are the values rendered in the report. Source datasets, author PDFs, licensed supplements, human participant-level records and download caches are obtained from their original repositories where needed. Read each provider’s access and reuse terms. The [archive manifest](tables/archive-manifest.csv) distinguishes included files from inputs and historical packages.
