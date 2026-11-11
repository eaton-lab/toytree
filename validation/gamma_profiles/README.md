# Gamma-shape profile diagnostics

## Purpose and contract

`toytree.infer.profile_sequence_tree_alpha(tree, alignment, alphas, ...)`
fixes each supplied alpha and refits branch lengths and any selected K80/HKY85
parameters on the same topology. It is a nuisance-refitted likelihood profile,
not a likelihood slice holding fitted lengths fixed. Category count and all
unselected parameters remain fixed. No existing fitting default changes.

The default result is a DataFrame indexed by supplied alpha in caller order.
It includes log likelihood, loss relative to the best successful grid score,
success/error status, retained warnings, and nuisance boundary/flatness flags.
`on_error="raise"` is the default; `"record"` keeps failed rows with NaN scores
and missing boundary/flatness flags, and emits a summary warning. All failures
still raise. Malformed grids always raise before fitting. Failed rows do not
become optima and an incomplete profile may conceal a better fit.

`full=True` additionally retains each full fitted result in grid order, the best
fit and alpha, and completeness, numerical flatness, and grid-boundary flags.
Default table-only calls discard full fit results after extracting diagnostics.
Each point starts from the same input tree/model; there are no order-dependent
warm starts. Generator parameter selections are materialized once. The fitting
method preserves tree topology, node features, root stems and input ownership.

Numerical flatness means at least two successful scores span at most 1e-6
log-likelihood units. A boundary flag means a grid endpoint lies within 1e-6
of the best score. These definitions diagnose the chosen grid, not a continuum.
They are not statistical tests or confidence intervals. Broad nonflat profiles
can still indicate weak information; flatness thresholds are not claims of
statistical precision. Scores are verified local fits, not certified global
optima. The returned best fit is a grid result, not continuous alpha estimation.

## Independent verification

`tests/infer/test_sequence_profile.py` contains 24 cases covering malformed
grids/options, reordered grids, explicit fitting-call equivalence, source
ownership, nuisance-parameter fitting at every point, errors/warnings, singleton
grids and boundary flags.

For an exact two-tip JC69 example, 80 matches and 20 mismatches have maximum
log likelihood `80 * log(0.8 / 4) + 20 * log(0.2 / 12)`. Gamma profiles at
alpha 0.1, 0.5, 1 and 10 agree with this value within 1e-8. Independent root
finding on the gamma-averaged JC69 mismatch probability verifies the fitted
path distance at each shape (absolute tolerance 2e-6). That check uses
`tol=1e-9` to resolve the distances more tightly than the default per-site
optimizer stopping tolerance. The flat scores accompany different path lengths:
this provides a concrete example of shape/length nonidentifiability.

Versioned `references.json` contains independent phangorn profiles for alpha
0.1, 0.2, 0.5, 1, 2 and 10 on the prior four-tip, 3,000-site JC69+Gamma fixture.
Both implementations fix the topology, use four conditional-mean categories,
and optimize branch lengths separately at every supplied shape. Tested with
R 4.3.3, phangorn 2.12.1 and ape 5.8.1. Log likelihoods agree within 2e-5 and
named pairwise path distances within 3e-4, without comparing Newick order.
Ordinary tests consume saved fixtures and do not require R.

The partial-failure test deliberately injects a rejected fit to verify row
retention, NaN scores, warning aggregation and exclusion from optimum selection.
It also checks default raising and all-failure raising. These are error-path
tests, not evidence that numerical failures cannot occur in empirical data.

## Regressions and tutorial

The combined inference/core/alignment/distance/rtree/mod suite completed with
**1,877 passed, 1 skipped, 1 known unrelated failure** (`regressions.log`).
All 885 inference tests passed within this run. The unchanged failure is
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`,
which expects “Compatibility only” in the make-ultrametric overview. Two
warnings are from deprecated parsimony compatibility tests.

The executed site-rate tutorial shows a peaked four-tip profile and a flat
two-tip profile, with independent-scale tree drawings showing the corresponding
length changes. The default two-tip simulation has fitted distances about 0.69
and 0.23 at alpha 0.1 and 10, with equal likelihoods. Code calls are separate
from display formatting. The documentation was rebuilt and inspected at 1200
and 650 pixels; tables/figures are readable and the intentionally emitted warning
remains in a horizontally scrollable output cell. No confidence cutoff is drawn.

## Performance and reproduction

`benchmark.py` measures a five-point profile over alpha 0.2, 0.5, 1, 2, 10 on
4- and 30-tip balanced trees with 1,000 simulated sites. Each configuration has
one discarded warm-up and three fresh-process measured repetitions, with BLAS,
OMP and MKL threads set to one and a five-minute limit per repetition. Measurements
run after regression tests finish. Raw records include numerical scores, warnings,
versions, elapsed time, and peak process memory. These are small-workload timings,
not large-tree scaling guarantees; profile cost depends on grid size and fitting
convergence. Full results retain more memory than the default table-only result.

Measured median times were **0.341 seconds** for four tips and **17.538 seconds**
for 30 tips (five grid points in each case). Peak process memory was 94.4 and
97.5 MiB, respectively. All repetitions completed within the time limit.
`summary.json` records these medians; `environment.json` records source hashes.

Reproduce with the development environment and one numerical thread:

```
python -m pytest tests/infer/test_sequence_profile.py
python validation/gamma_profiles/generate_references.py
python validation/gamma_profiles/benchmark.py
python validation/gamma_profiles/summarize.py
```

Only fixture regeneration requires R/phangorn. Category definitions and the
existing fit checks are documented in [gamma-site-rate validation](../gamma_site_rates/README.md).
