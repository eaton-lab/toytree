# Common scales for fixed-model mixture edge probes

2026-10-12. Category scale factors depend on the two fixed flanks, not the trial
branch length. Prepare one common scale per pattern and sum weighted category
probabilities and derivatives on that scale. This removes repeated category
logarithms and log-sum-exp operations from scalar branch trials.

The implementation keeps the positive-state cancellation fallback. If the
scaled total is below 1e-64 or arithmetic becomes nonfinite, it evaluates the
original log-space point instead. Extreme rate eigenvalues above 1e100 and
single-category inputs retain the original optimizer path. These guards control
floating-point representation; optimization and acceptance tolerances do not
change. A category whose scale underflows must still be recovered if the
dominant category has zero probability.

The production implementation shares the scalar Newton loop with the original
coordinate fitter. Force-inlining that private helper preserves disk caching;
an initial non-inlined function-argument implementation generated uncacheable
Numba globals and was corrected. Fresh-process tests confirm disk-cache hits and
identical outputs for both optimizers.

## Measurements

The standalone prototype uses an isolated empty cache, one full warm-up, and
three alternating complete-search pairs, CPU 2 and one BLAS thread:

| Dataset | Existing retained-transform fitter | Common scale | Reduction |
| --- | ---: | ---: | ---: |
| GTR + gamma, 100 tips, seed 17 | 16.69925 s | 15.23136 s | 8.79% |
| GTR + gamma, 300 tips, seed 17 | 53.48150 s | 50.08626 s | 6.35% |

All twelve measured searches complete with RF zero and independent likelihood
agreement. Proposal/refit counts and stop status agree; final likelihoods differ
by at most 1e-8. Three repetitions are exploratory evidence, not the final
five-repetition parity panel. Current-source production timings still require
fresh matched measurement after integration with the shared optimizer.

Thirteen focused numerical tests cover all six models, invariant/gamma mixtures,
zero through long edges, ambiguity, and the dominant-zero/underflow fallback.
The first test run omitted required GTR exchangeabilities in its fixture; this
fixture was corrected without loosening assertions. A broader focused suite
passes 111 tests before the cache-inlining fix; 63 relevant tests pass afterward,
with no cache warnings. Two fresh-process cache tests also pass.

A separate derivative-matrix caching variant was slower and is **not adopted**;
its source and measurements are retained as cached_derivatives.py and
cached-derivatives.json. Public documentation remains on hold.

The integrated shared Newton helper was rechecked against the standalone
prototype: all paired evaluation counts match and local likelihoods match
exactly. Median runtime ratios are 1.021 (constant) and 1.014 (gamma), within
observed timing variation; see `check_shared.json` and `shared-summary.json`.
