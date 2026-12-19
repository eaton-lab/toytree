# Analytic sequence likelihood gradients

This pass keeps the public sequence-inference interfaces, model scope, default
branch-only fitting, result fields, dependencies, and numerical acceptance
criteria unchanged. It replaces optimizer-time numerical model derivatives for
K80/HKY85 with analytic derivatives. It does not add topology search or among-site
rate variation.

## Calculation and safeguards

`ModelCoordinates.derivatives` differentiates the rate generator in the actual
optimizer coordinates: log kappa and three reference-category softmax coordinates
with the configured frequency floor. It differentiates both the raw generator
and its expected-rate normalization, including stationary-frequency changes.
Using unscaled exchangeabilities avoids a spurious derivative at kappa = 1.

Transition derivatives use the Frechet derivative of the matrix exponential in
the reversible generator's eigenbasis. Stable exponential divided differences
handle repeated eigenvalues and zero-length edges without differentiating
eigenvectors. The stationary eigenvalue derivative is exactly zero; enforcing
this identity prevents roundoff amplification for extremely long branches.

The existing outside traversal contracts each transition derivative with a
four-by-four sensitivity matrix, rather than constructing a sites-by-states
array for every model parameter. The root-prior derivative is included
separately. Fully unknown columns contribute exactly zero scores.

Unused tip outside messages and unused prefix/suffix products are skipped.
Completed outside messages are released. The general scaled calculation still
handles unary nodes and polytomies without dividing by sibling contributions.
No transition derivatives are computed for fixed-model fits.

The optimizer still uses the same bounds, deterministic starts, stopping rules,
solver fallback, finite-difference verification, feasible local probes, projected
gradient check, and warnings. Analytic gradients do not replace the independent
numerical acceptance checks.

## Independent validation

`tests/infer/test_sequence_gradients.py` checks generator and root-frequency
derivatives against central finite differences; transition derivatives against
SciPy's independent `expm_frechet`; and full likelihood scores against separately
evaluated likelihood differences. Cases include kappa bounds, equal/repeated
eigenvalues, unequal and near-floor frequencies, zero and long edges, singleton
trees, unary roots/chains, polytomies, both ambiguity policies, and missing sites.
The stationary-limit checks include lengths through 1e308.

Complete fits are compared to the frozen numerical-gradient implementation at
three simulation seeds. Existing phangorn fixtures, finite-difference edge-score
tests, bounds/flatness tests, and input ownership/root allocation tests remain in
the inference suite. Reference agreement is numerical evidence under the tested
models, not proof of model adequacy or a global likelihood maximum.

## Reproduction and benchmarks

Run with the repository's development environment and one numerical thread:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/infer/test_sequence_gradients.py tests/infer/test_sequence_parameters.py
OPENBLAS_NUM_THREADS=1 python validation/sequence_gradients/benchmark.py
```

`reference_sequence_tree.py` and `reference_sequence_parameters.py` preserve the
pre-change implementation. Their relative helper import is redirected only to
load the frozen helper. The benchmark uses balanced trees with 30 or 100 taxa,
1,000 HKY85-simulated sites, seed 42, kappa 3 and frequencies .35/.15/.20/.30.
It compares complete branch-only and joint fits, including both starting models
and all final verification work. Each case has a warm-up and three measured
fresh processes, a five-minute per-process timeout, and one BLAS/OpenMP thread.
Peak RSS is whole-process memory, including Python imports, data preparation,
and the fit. No spare likelihood context is retained while fitting.

These cases test a particular tree shape, alignment length, and model. They do
not predict runtimes for every dataset or optimizer trajectory. Fixed-model
fitting still spends substantial time on traversal and final numerical checks.

### Measured results

All 32 warm-up/measured cases completed within the limit, without fit warnings.
The final small joint cases were remeasured after the stationary-limit safeguard;
`preliminary_small_joint.jsonl` preserves the earlier measurements separately and
is excluded from the summary. Fixed-model calculations do not use that safeguard.
`environment.json` records the CPU/platform and source hashes; raw rows include
Python, NumPy, and SciPy versions. Timings below are medians of three repetitions.

| Taxa | Fit | Previous seconds | Current seconds | Reduction | Previous/current peak MiB |
| --- | --- | ---: | ---: | ---: | ---: |
| 30 | Branch lengths | 1.481 | 1.276 | 13.8% | 99.1 / 98.3 |
| 30 | Lengths + HKY85 parameters | 9.328 | 4.589 | 50.8% | 99.4 / 98.6 |
| 100 | Branch lengths | 14.146 | 12.693 | 10.3% | 116.3 / 111.1 |
| 100 | Lengths + HKY85 parameters | 47.242 | 37.900 | 19.8% | 113.4 / 109.4 |

Fixed-model fits have identical likelihoods. Joint likelihood differences are at
most 2.2e-11 and parameter differences at most 1.6e-9 in these cases. Complete
joint-fit pruning evaluations decrease from 1,983 to 881 at 30 taxa and from
3,110 to 2,494 at 100 taxa. These counts include numerical verification, not just
optimizer evaluations. Memory benefits are modest and include process noise;
the main demonstrated benefit is reduced fitting time.

The smaller speedup at 100 taxa is consistent with the larger remaining cost of
independent checks over every fitted edge and start. Do not remove these checks
to advertise a larger speedup. `profile_fit.py` separately profiles the current
30-taxon joint fit; its instrumented timings are not mixed with the table above.
The next scientific extension can build on this validated score calculation to
add finite among-site rate mixtures, followed by discrete gamma. Rate mixtures
will multiply pruning work, so their implementation should retain compression
and benchmark memory as well as evaluation time.

## Regression and documentation outcome

The full inference, core (including Alignment), distance, modification/rooting,
and random-tree suites completed with **1,770 passed, one skipped, one failed**.
All inference tests passed. The skip is the existing alien-tree redesign marker.
The only failure is the pre-existing time-tree documentation assertion requiring
`Compatibility only` in `make-ultrametric`; it is unrelated to this change and
was not modified. The previously failing node-height test now passes after its
separate correction. `regressions.log` retains the run summary.

The 49 new derivative/differential cases pass alongside the existing phangorn
reference and fitting tests. Ruff checks pass for changed production code, tests,
and benchmark utilities. The canonical `infer-sequence-tree` notebook was
executed and saved, republished, and the documentation build completed. The
parameter comparison figure and table were inspected at 1200- and 650-pixel
viewport widths; numerical examples and the new validation links were checked.

The separately instrumented 30-taxon profile spends about 4.69 of 4.93 seconds
in pruning evaluations; normalized partial calculations account for about 2.80
seconds of cumulative time, and finite-difference score verification about 0.98
seconds. These nested times overlap and must not be summed. Transition/model
matrix derivatives are no longer the dominant cost. Future performance work
should target scaled traversal kernels while retaining numerical verification.
