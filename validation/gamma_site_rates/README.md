# Discrete-gamma site rates and fixed-topology shape fitting

## Contract

`SiteRateMixture.discrete_gamma(alpha, ncategories=4)` uses conditional mean
rates within equal-probability bins of a mean-one gamma distribution. Rates
and equal weights are immutable. The factory retains `alpha`; manually
constructed categories have `alpha=None`. A single category is homogeneous.
Unrepresentable positive category means raise rather than becoming invariant
categories. Ordinary fixed-mixture and homogeneous calls retain their behavior.

`fit_sequence_tree(..., fit_alpha=True)` estimates log alpha within
`alpha_bounds=(0.05, 100)` on a supplied topology, with at least two gamma
categories. Branch lengths and selected K80/HKY85 parameters can be estimated
jointly. Category count stays supplied. Initial alpha must be within bounds.
The fitted `rate_mixture` and `parameters.loc['alpha']` support reproducible
rescoring; the source mixture, tree, and alignment remain unchanged. The
workflow forwards these options through `fit_kwargs`. Distance calculations
and bootstrap distance replicates retain their independently supplied mixture.

Category-rate derivatives use centered log-shape differences with step 1e-5.
Analytical category edge scores provide the chain rule through pruning. Separate
whole-objective differences, projected gradients, and feasible perturbations
check each candidate optimum, including the shape coordinate. The existing
supplied/neutral deterministic starts and checked fallback solver are retained.
Boundary or locally flat estimates warn. Local flatness is a numerical check,
not a profile-likelihood confidence interval; passing it does not establish
strong identification, a global optimum, or biological model adequacy.

## Independent numerical evidence

`tests/infer/test_gamma_site_rates.py` covers:

- Conditional means checked by numerical integration of the gamma density,
  across alpha 0.05–100; mean-one normalization, ordered positive rates,
  one category, malformed inputs, and unrepresentable rates.
- Convergence toward homogeneous likelihood at alpha 1,000,000.
- Log-alpha derivatives checked against whole-likelihood finite differences
  at alpha 0.05, 0.5, 10, and 100.
- Joint HKY85 frequency/kappa/shape fitting, bounds, fixed-shape behavior,
  source ownership and stem preservation, exact rescoring, and workflow routing.
- Versioned phangorn conditional means for alpha 0.1, 0.5, 1, 10, 100 and
  1, 2, 4, 8 categories. Rates agree within relative 2e-12 / absolute 1e-14.
- Matched JC69+Gamma likelihood and fixed-topology branch/shape fit using
  R 4.3.3, phangorn 2.12.1, ape 5.8.1. Both implementations use conditional
  means, four categories, no invariant component, and the same alignment.
  Initial likelihood tolerance is 1e-8; fitted likelihood 2e-5, alpha 2e-4,
  and named pairwise path distances 2e-4. No topology search is performed.

The phangorn fit has log likelihood -11254.7853606063 and alpha
0.5260816241. ToyTree obtains -11254.7853596626 and alpha 0.5261415918.
Ordinary tests read `references.json` and do not require R. Regenerate with
`python validation/gamma_site_rates/generate_references.py` (requires phangorn).
The preexisting site-mixture enumeration, model-gradient, simulation, and
bootstrap tests remain in `tests/infer/test_site_rates.py`.

## Simulation recovery and limitations

`study.py` simulates 3,000 sites on a four-tip tree, using alpha 0.2, 0.5, 2,
and 10 with four categories and seeds 12, 24, 48. It compares homogeneous,
known-shape, and estimated-shape branch fits. All 36 fits completed without
failures. Estimated alpha values were:

| Generating alpha | Seed 12 | Seed 24 | Seed 48 |
| --- | ---: | ---: | ---: |
| 0.2 | 0.191 | 0.201 | 0.192 |
| 0.5 | 0.526 | 0.507 | 0.468 |
| 2 | 1.955 | 2.143 | 1.645 |
| 10 | 16.079 | 5.063 | 5.091 |

The larger spread near the homogeneous limit is a practical caution about
identification, despite successful numerical checks. These are small matched
model simulations, not universal recovery guarantees or calibrated intervals.
`study.json` retains likelihoods, branch errors, timing, and solver diagnostics.
Gamma shape does not model lineage-specific rates, adjacent-site dependence,
indels, or changing topology. Invariant-proportion estimation is deferred.

## Full-fit cost

`benchmark.py` uses the same simulated 1,000-site alignment for each assumption,
with 4 and 30 taxa. Each setting has one discarded warm-up and three measured
fresh-process runs, one thread, and a five-minute repetition limit. The final
measurements were run after stopping concurrent regression tests. No cases
timed out. Full fitting includes independent verification; it is not a single
likelihood-kernel timing. `benchmark.jsonl` retains all repetitions, versions,
thread settings, likelihoods, solver counts, and process peak memory.

| Taxa | Homogeneous seconds | Fixed gamma seconds | Estimated gamma seconds |
| --- | ---: | ---: | ---: |
| 4 | 0.023 | 0.062 | 0.118 |
| 30 | 0.981 | 3.057 | 5.919 |

Peak process memory was approximately 94 MiB and 97–98 MiB, respectively.
The additional cost includes category pruning and shape optimization; fitting
alpha can require more evaluations, so cost is not determined only by category
count. These modest workloads do not establish large-tree scaling. Raw timing
variation is retained; local runtime depends on convergence and the machine.
`summary.json` and `environment.json` record medians and source hashes.

## Regression and documentation checks

The complete inference suite passed: **861 passed, 1 skipped**, with two
expected deprecated-parsimony warnings (`inference.log`). The gamma-specific
suite contains 37 cases. The relevant inference/core/alignment/distance/rtree/mod regression run had
**1853 passed, 1 skipped, 1 known unrelated failure** (`regressions.log`).
The release-status documentation failure expects
“Compatibility only” in the unrelated make-ultrametric overview. An earlier
run also included all PCM tests; it was interrupted after reaching unrelated
comparative-model tests, then replaced by this completed relevant run. The
incomplete progress log is retained as `expanded-interrupted.log` and is not
counted as a successful regression run. Sequence simulation tests are included
in the inference suite.

Executed and saved the site-rate tutorial and refreshed its model/fitting
cross-links, rebuilt documentation, and inspected the three-panel comparison
and parameter table at 1200- and 650-pixel widths. The displayed likelihoods
and alpha agree with executed output. Category count and topology stay fixed;
there is no invariant-proportion estimation or pairwise alpha estimation.

## Reproduction

Use `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` and run:

```
python -m pytest tests/infer/test_gamma_site_rates.py tests/infer/test_site_rates.py
python validation/gamma_site_rates/generate_references.py
python validation/gamma_site_rates/study.py
python validation/gamma_site_rates/benchmark.py
python validation/gamma_site_rates/summarize.py
```

The mathematical approximation follows [Yang (1994)](https://pubmed.ncbi.nlm.nih.gov/7932792/).
