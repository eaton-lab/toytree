# Stable short-branch transition probabilities

The preceding cached-NNI work exposed discrepancies between complete NumPy and
compiled scores for tiny edges and rare equilibrium bases. Both implementations
formed `V exp(Lambda*t) V.T` and consequently subtracted order-one quantities to
recover tiny off-diagonal probabilities. A zero-length special case did not
protect positive lengths near zero.

For `t * max(abs(eigenvalues)) <= 0.1`, public nucleotide transitions, batched
NumPy pruning/NNI transitions, and compiled transitions now instead form
`I + V expm1(Lambda*t) V.T`, including the reversible frequency transformation.
Longer branches retain the preceding calculation. Validation, normalization,
root handling, and optimizer acceptance thresholds are unchanged.

## Independent checks

`probe.py` compares F81, HKY85 (kappa 1,000), and strongly unequal GTR rates with
`scipy.linalg.expm(Q*t)`. Rare-base frequencies range from 1e-4 to 1e-9, and lengths
from 1e-16 to 10. `reference_numba.py` preserves the preceding compiled kernel.
The worst relative off-diagonal error at lengths <= 1e-8 drops from approximately
15,124 to 1.08e-10. Relative error is essential here: an absolute tolerance alone
can accept a badly estimated extremely small probability.

`local_stress.py` repeats the previous complete-local-likelihood stress cases.
The worst compiled/NumPy discrepancy drops from approximately 3.6e-6 to 7.1e-14
in mean negative log likelihood. The older JSON field `legacy_numpy_error` now
records the two corrected complete paths; original measurements remain in
`validation/nni_probe_cache/stress.json`. Cached probes retain their guards.
These are specific tested regimes, not a proof of accuracy for all possible
rate matrices.

The exact-arithmetic pruning regression supplies the corrected transition
matrices to both pruning implementations, preserving bitwise comparison of
pruning arithmetic without rewriting the frozen reference. The independent
matrix-exponential tests cover transition construction. The stalled-fit fixture
now accepts either two or three optimizer stages while retaining independent
stationarity checks; a separate controlled test still exercises and bounds the
third stage.

## Cost and remaining work

`timing.py` uses single-threaded, warmed, alternating runs of one million
compiled 4-by-4 transitions. Three-repetition medians were 0.0702 -> 0.0780 seconds
for short branches and 0.0700 -> 0.0754 seconds for ordinary branches. This is an
8–11% microkernel cost, not a measured complete-search slowdown. Complete-search
performance and endpoint comparisons remain to be measured before combining
this record with the earlier parity benchmarks. The correction addresses
numerical accuracy; it does not establish phangorn speed parity.

Run the three scripts as modules from the repository root with
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`. Ordinary tests are in
`tests/infer/test_short_transitions.py`; Numba checks are optional.

## Regression results

The accelerated full inference suite passed **2,173 tests**, with one intentional
alien-tree skip and three warnings (73.98 seconds). The focused new-transition
and cached-probe tests passed 34 tests. The exact pruning and branch-reliability
regressions passed 259 tests after the test-contract adjustments described above.
Ruff passed on the new validation/tests and transition modules. The subsequent default-backend run passed all 2,173 inference tests;
complete-search endpoint and timing checks are recorded in
`validation/stable_search_profile`. No inference defaults or public signatures changed.
