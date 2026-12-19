# Compiled directional messages for NNI caches

## Implementation

When the explicit compiled NNI backend is selected, cache construction now uses
the existing `accumulate_message` kernel from coordinate branch fitting. It
multiplies and normalizes each directional contribution in place, retaining the
same per-contribution scaling. The kernel uses strict floating-point arithmetic
and positive-state transitions. Transition validation, neighbor order, model,
optimization policies and acceptance tolerances are unchanged. NumPy remains
the default and does not import the compiled helper on this path.

This removes temporary contribution/normalization arrays and repeated NumPy
reductions during cache construction. It changes neither the graph nor the
likelihood formula. Original input trees, alignments and model objects remain
unchanged. The previous construction is saved in `reference.py`.

## Matched measurements

All other optional accelerators enabled identically, single-threaded BLAS, five
alternating empirical pairs after two warm-ups. Timers include the public search
and internal checks, exclude parsing, starting-tree creation and external
rescoring, and finish before regression tests begin.

| Empirical HKY search | Previous | Compiled messages | Reduction |
| --- | ---: | ---: | ---: |
| Woodmouse | 0.14504 s | 0.13968 s | 3.7% |
| Mammals | 0.78177 s | 0.74099 s | 5.2% |

Three pairs after one warm-up for fixed-model simulated searches, 1,000 sites:

| Workload | Previous | Compiled messages | Reduction |
| --- | ---: | ---: | ---: |
| 30 tips, seed 11 | 0.43348 s | 0.40383 s | 6.8% |
| 30 tips, seed 19, gamma | 1.63765 s | 1.56074 s | 4.7% |
| 100 tips, seed 11 | 0.99419 s | 0.91155 s | 8.3% |
| 100 tips, seed 23 | 0.99581 s | 0.94962 s | 4.6% |

All paired topologies, proposal/refit counts, stopping states and scores agree
within the existing 1e-7 score tolerance. Simulations recover their generating
topologies. These examples are not a general topology-recovery guarantee.
Relative to **previously measured** phangorn 2.12.1 empirical medians of
0.043/0.251 seconds, remaining ratios are 3.25/2.95. No new R timing is claimed;
fit and stopping policies still differ. Speed parity remains unachieved.

## Independent validation

Tests compare every directed message, each local proposal score and gradient,
and whole-tree likelihoods across six nucleotide models and constant, invariant
and gamma rates. Cases include ambiguity, missing observations, zero/very short/
long edges, impossible patterns, and 64-tip balanced and ladder trees. Message
comparisons use strict absolute/relative tolerances; no existing tolerance was
widened. Extreme short-edge tests use the current independent NumPy pruning path,
because the older frozen scorer predates stable short-branch transitions.

`check.py` independently rescores 20 empirical endpoints and six previously saved
R endpoints with frozen NumPy pruning. `scaling.py` independently rescores all
24 measured scaling endpoints, and `check.py` checks paired scores and work.
The frozen scorer is suitable for these saved benchmark endpoints. Inputs remain
unchanged. Tests, versions and source hashes are saved beside this record.

Reproduce serially with OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and
MKL_NUM_THREADS=1:

- `python -m validation.nni_message_accumulation.final_benchmark`
- `python -m validation.nni_message_accumulation.scaling`
- `python -m validation.nni_message_accumulation.check`

The separate warm-start and capped-screening experiments in `../screen_warm_start`
and `../screen_effort` did not demonstrate a worthwhile speedup and were not
adopted. Their measurements led to profiling message construction instead.

## Final checks

The accelerated inference/core/distance/rooting selection passed **2,798 tests**,
with one intentional skip and three existing warnings. The 21 new cases include
impossible patterns and both long-tree shapes. Ruff passed. Prose-only notebook
changes retained verified outputs, were published and built successfully, and
passed generated-HTML checks. No live browser inspection was performed.

A separate selection with default environment settings passed **148 NNI tests**.
Compiled-only tests skip when the optional Numba dependency is unavailable.
