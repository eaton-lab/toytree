# Fixed-topology reversible parameter fitting

This record covers F81 frequency estimation, TN93's two transition ratios, and
GTR's five independent exchangeability ratios, optionally estimated together
with equilibrium frequencies, branch lengths, and discrete-gamma shape.
Existing branch-only calls and K80/HKY85 selections retain their behavior.

## Parameterization and safeguards

`fit_sequence_tree` accepts `fit_parameters=("base_frequencies",)` for F81;
TN93 also accepts `"kappa"`, estimating separate AG and CT ratios relative to
transversions. GTR accepts `"exchangeabilities"`, estimating AC, AG, AT, CG,
and CT relative to GT=1. The sixth common rate scale is redundant because Q is
normalized to one expected substitution per site. The reference GT row is
reported as fixed, not as a sixth estimate. Selecting frequencies alone leaves
supplied exchangeabilities fixed.

Positive rate ratios use log coordinates. `kappa_bounds` applies to both TN93
ratios; `exchangeability_bounds=(1e-3, 1e3)` applies to GTR's five estimated
ratios. Supplied starts must satisfy the bounds. Frequency estimation retains
the existing floor-softmax coordinates and `min_frequency` rule. Boundaries and
locally flat estimates are reported; starting values are not silently clipped.
Selected rate coordinates always precede frequency coordinates, independent of
selection order. Common scaling of GTR starting exchangeabilities cancels.

The normalized-Q and equilibrium-frequency derivatives are analytical. Complete
fits retain independent numerical derivative and optimality checks, convergence
checks, supplied and neutral starting points, and explicit failure reporting.
These safeguards do not guarantee a global optimum or provide confidence limits.
The same selections and bounds pass through gamma profiles and workflow
`fit_kwargs`. Profile points refit the selected nuisance parameters independently.
Invariant-proportion estimation and topology search are outside this change.

## Independent numerical checks

`tests/infer/test_reversible_parameters.py` contains 49 passing cases:

- Normalized-Q, frequency, and pruning scores against finite differences; matrix
  exponential derivatives against SciPy's independent Frechet implementation.
- Normal and repeated eigenvalues, zero and very short branches, unary/binary
  root representations, partial observations, and gamma mixtures.
- F81/equal-rate GTR and HKY85/constrained TN93/GTR reductions; combined TN93
  transition derivatives recover the shared HKY85 derivative.
- Selected parameter combinations, arbitrary selection order, common GTR scales
  from 1e-200 to 1e200, rare frequencies and large fixed exchangeabilities,
  bounds, unsupported selections, input ownership, profiles, and workflow routing.
- Independent R likelihood fits, fitted named paths, and rescoring of returned
  models. An intentionally restricted GTR rate reaches its bound and warns.

`references.json` stores a reproducible six-tip, 5,000-site GTR+Gamma simulation
and F81, TN93, GTR, and GTR+Gamma fits. Reference versions are R 4.3.3,
phangorn 2.12.1, and ape 5.8.1. Trees, observations, reversible model constraints,
and four conditional-mean gamma categories are matched.

The reference starts with `phangorn::optim.pml`. Its alternating routine stopped
slightly short on this dataset even with tight controls. `reference.R` therefore
also jointly optimizes **the same phangorn likelihood** using R's BFGS optimizer
in log-length/rate/shape and frequency-logit coordinates. Both native and polished
scores are retained, with the polishing convergence code. No ToyTree score or
fitted parameter is used by this reference optimization.

| Model | Native optim.pml log likelihood | Jointly polished reference |
|---|---:|---:|
| F81 | -24449.3651051395 | -24449.3650543717 |
| TN93 | -24050.9493384391 | -24050.9493006744 |
| GTR | -24000.5006363356 | -24000.5006037805 |
| GTR+Gamma | -23650.3748253106 | -23650.3747530318 |

ToyTree agrees with the polished reference within absolute tolerances of 3e-5
in total log likelihood, 3e-3 in GT-relative rates and alpha, 2e-4 in frequencies,
and 4e-4 in named tip-to-tip distances. These are the original test tolerances;
they were not widened to accommodate the native alternating optimizer's stopping
point. Ordinary tests read saved fixtures and do not require R.

## Simulation recovery

`study.py` uses the same six-tip history, 4,000 sites, and seeds 12, 24, and 48
for each generating/fitting family. All 12 fits completed; all results, warnings,
and any failures are retained in `study.json`. Ranges below are across three
replicates, not confidence intervals.

| Generating/fitted family | Frequency MAE | Edge-length MAE |
|---|---:|---:|
| F81 | 0.0035–0.0073 | 0.0041–0.0076 |
| TN93 | 0.0027–0.0070 | 0.0069–0.0099 |
| GTR | 0.0052–0.0074 | 0.0050–0.0093 |
| GTR+Gamma | 0.0036–0.0046 | 0.0066–0.0078 |

For generating alpha 0.7, the three estimates were 0.744, 0.762, and 0.715.
GTR rate-ratio MAE across all six GT-normalized entries ranged from 0.160–0.298
without gamma and 0.125–0.338 with gamma. That average includes the fixed GT
entry. This small, correctly specified study checks recovery under known
conditions; it does not establish robustness to model or topology misspecification.

## Runtime and memory

`benchmark.py` measures complete fits in fresh processes with BLAS/OpenMP/MKL
thread counts set to one. Each setting has one excluded warm-up and three measured
repetitions, with a 300-second limit. All completed. The same 1,000-site
GTR+Gamma simulation is used across fitting families at each size; homogeneous
fits are consequently misspecified. Timing excludes simulation and imports;
peak RSS includes the entire process, including both. No simultaneous test or
notebook execution was running during these fits.

| Fit | 6 tips, median seconds | 30 tips, median seconds | 30 tips, maximum RSS MiB |
|---|---:|---:|---:|
| F81 | 0.094 | 1.952 | 98.2 |
| TN93 | 0.113 | 2.271 | 97.8 |
| GTR | 0.155 | 3.005 | 98.0 |
| GTR+Gamma | 0.966 | 12.782 | 98.0 |

These modest workloads establish costs for the new options, not a scaling claim
for large trees or a speed comparison with phangorn. Gamma adds category work and
another fitted parameter. Pattern diversity, branch lengths, starting values,
and optimization steps all affect cost. Raw repetitions, likelihoods, solver
results, warnings, versions, thread settings, and source hashes are saved in
`benchmark.jsonl`, `summary.json`, and `environment.json`.

## Regression and documentation checks

The inference, core, distance, random-tree, and modification suites produced
**1,926 passed, 1 skipped, and 1 unrelated pre-existing failure** in 37.36 seconds.
The failure is
`tests/mod/test_pl_release_status.py::test_public_docs_have_scoped_statuses_without_selector_claims`:
it expects the phrase “Compatibility only” in the time-tree overview. It is
unrelated to these sequence methods and is retained in `regressions.log`.
The alien-tree suite remains intentionally skipped pending redesign.

The canonical `infer-sequence-tree` notebook was executed and saved. Its new
F81/TN93/GTR comparison reports likelihoods -26871.090, -26127.926, and
-26058.221 on a separate homogeneous GTR simulation. Workflow and site-rate
cross-links were updated, pages published, and documentation rebuilt. The
three-panel figure, score display, and rate table were inspected at 1280- and
700-pixel viewport widths. The figure uses right-facing trees, independent
scales, and 14-point tip labels. No API defaults were changed.

## Reproduce

Run from the repository root with the development environment active:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_reversible_parameters.py -q
OPENBLAS_NUM_THREADS=1 python validation/reversible_parameters/generate_references.py
OPENBLAS_NUM_THREADS=1 python validation/reversible_parameters/study.py
python validation/reversible_parameters/benchmark.py
python validation/reversible_parameters/summarize.py
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer tests/core tests/distance tests/rtree tests/mod -q
python docs/nb_to_md.py infer-sequence-tree
zensical build
```

Reference regeneration requires R, phangorn, and ape. See `reference.R` for the
matched constraints and joint polishing procedure; do not replace reference
values with outputs from the implementation under test.
