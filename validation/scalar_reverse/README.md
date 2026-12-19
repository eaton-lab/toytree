# Reverse-pruning normalization study

The optional compiled pruning backend now reuses a reciprocal across the four DNA
states during reverse-pass normalization. Very small, subnormal divisors still
use direct division, preventing reciprocal overflow. `fastmath=False`, likelihood
scaling, transition construction, model derivatives, independent optimality checks,
and all acceptance/fallback rules remain unchanged. Public defaults are unchanged.

## Alternatives tested

Explicit four-state loop expansion did not consistently improve time: the 300-tip
case was about 3% slower (`unrolled.json`). Processing sibling work one site at a
time was 20–23% slower (`site_major.json`). Neither is in production. The source
and generation scripts are retained to make these experiments reproducible.

## Retained improvement

Five alternating warmed repetitions, each averaging twenty evaluations, used
30, 100, and 300 taxa at 2,000 sites. The complete likelihood-plus-gradient call
(including transition construction) changed as follows:

| Taxa | Reference median | Reciprocal median | Reduction |
| --- | ---: | ---: | ---: |
| 30 | 3.601 ms | 3.296 ms | 8.5% |
| 100 | 12.564 ms | 11.556 ms | 8.0% |
| 300 | 37.813 ms | 34.514 ms | 8.7% |

Three alternating warmed complete mammal searches had medians 10.505 -> 10.219
seconds (2.7% improvement). All six endpoints preserve topology, score within
1e-7, proposal/refit counts, coordinate-stall stopping, and verification flags.
Frozen NumPy pruning independently rescored every endpoint. This modest gain does
not establish phangorn parity; no new R comparison was run in this study.

Likelihoods are unchanged because the forward pass is untouched. Multiplication
by a reciprocal changes reverse-pass rounding slightly. Twenty-four differential
cases check branch and model gradients against the preceding kernel with 1e-12
relative and 1e-10 absolute tolerances, tighter than existing pruning regression
tolerances. They cover all six models, ambiguity/missing policies, an invariant
category, and zero/tiny/long branches. A separate test forces a subnormal
normalization divisor and requires finite results matching direct division.

## Reproduction

Run modules `validation.scalar_reverse.benchmark`, `.search`, and `.check` from
the repository root with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`.
Compiler warm-up is excluded; search timing includes ordinary workspace setup.
Run `pytest tests/infer/test_reverse_normalization.py` for production checks.
`reference.py` freezes the previous kernel; the benchmark and search harnesses
explicitly select it even after production adopts the candidate. Do not run
CPU-heavy work concurrently with timing. Raw search results, microbenchmarks,
and rejected variants are retained alongside this record.

Further work should target local NNI optimization and repeated whole-tree refits,
which remain major contributors to the gap with phangorn. Repeated low-level
changes that do not improve complete-search timing should not be promoted merely
because one component becomes faster.

## Regression results

The accelerated inference, core, distance and rooting selection passed 2,709
tests with one intentional alien-tree skip and three warnings (80.41 seconds).
The changelog was updated and documentation rebuilt successfully. No tutorial
examples or figure outputs changed. Environment versions and source hashes are
recorded in `environment.json`; regression counts are in `regressions.json`.
