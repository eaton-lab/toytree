# Profile after first-verified fitting: quartet caching experiments

The preceding joint-start scheduling change was progress, but did not achieve
speed parity. This study profiles the faster configuration and tests whether
repeated quartet calculations can be reused. **No production changes were made:**
the experiments did not demonstrate a complete-search benefit.

## Profile

`profile_search.py` enables compiled pruning and NNI, coordinate branch fitting,
NNI screening, compatible batching, and first-verified joint fitting. After
warm-up, the mammal search took 1.147 profiled seconds. The saved profile attributes
0.598 cumulative seconds to eight fits, including 0.386 to three parameter fits;
170 local NNI fits took 0.352 seconds, including 0.240 in screening. These times
overlap and profiling adds overhead. They identify work rather than provide
unprofiled speed estimates.

## Alternatives and decision

1. `cached_quartet.py` builds the four pendant contributions once per sweep and
   updates only the changed contribution and transition matrix. The central edge
   changes no pendant contribution. Optimization order and scalar iteration
   limits remain unchanged. It adds a contribution array and indexed views.
2. `coordinate_allocating.py` caches positive-state fallback transition derivatives
   across patterns at each scalar trial length. It initializes empty scratch arrays
   eagerly, then constructs all category derivatives when fallback is first used.
3. `coordinate_cached.py` makes those scratch arrays lazy instead. The derivative
   quartet uses the unchanged factor construction, isolating this alternative
   from contribution caching. The allocation experiment is preserved separately.

All experiments use five alternating measured pairs after two warm-up pairs,
single-threaded numerical libraries, and identical other acceleration settings.
The timer covers the public search call, excluding input parsing, starting-tree
construction, and external rescoring. Work instrumentation is separate. No tests
or other benchmarks ran concurrently with timing runs.

| Alternative | Input | Reference median (s) | Prototype median (s) |
|---|---|---:|---:|
| Contribution cache | woodmouse | 0.1708 | 0.1723 |
| Contribution cache | mammals | 0.9826 | 1.0043 |
| Lazy derivative cache | woodmouse | 0.1688 | 0.1710 |
| Lazy derivative cache | mammals | 0.9894 | 1.0800 |
| Eager derivative cache | woodmouse | 0.1714 | 0.1729 |
| Eager derivative cache | mammals | 0.9735 | 1.1350 |

The contribution cache gave no benefit. Derivative caching made mammal timings
worse, even with lazy scratch storage. These observations do not establish exactly
which allocation, indexing, or compiler behavior caused the regressions, but they
are sufficient to reject the changes for these workloads. Raw pairs retain host
timing variation; do not interpret small median differences as precise overhead
measurements. There is no new phangorn timing or speedup claim in this study.

## Correctness evidence

`check_kernels.py` passed **702 exact comparisons** over six nucleotide models,
constant, invariant, and gamma rates, all local NNI neighborhoods of the small
example, ambiguous/missing bases, and scalar lengths from zero and 1e-12 to ten.
Cached scalar likelihoods and first/second derivatives match the original point
kernel exactly (including undefined values). Cached two-sweep fitted lengths,
evaluation counts, and statuses match the original sweep exactly.

`check.py` independently rescores all **60 empirical search endpoints** using
frozen NumPy pruning. They agree with reported scores and paired reference
endpoints within 1e-7 log-likelihood units. Topology, proposal/refit counts,
stopping reasons, and completion/verification flags agree. These checks validate
the experiments on their tested inputs; they do not justify shipping a slower
kernel or claim universal inference equivalence.

## Reproduction and limits

From the repository root in the development environment:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.first_fit_profile.profile_search
python -m validation.first_fit_profile.benchmark
python -m validation.first_fit_profile.derivative_benchmark
python -m validation.first_fit_profile.check_kernels
python -m validation.first_fit_profile.check
```

`benchmark.py` measures contribution caching; `derivative_benchmark.py` measures
the lazy derivative cache. To reproduce the eager allocation experiment, import
`coordinate_allocating` instead of `coordinate_cached` in `derivative_quartet.py`
and use separate output filenames. Saved allocation results must not be confused
with the lazy run. `summary.json` records medians; `environment.json` records
versions and source hashes. The legacy mode labels `reference` and `compiled`
distinguish original/prototype kernels; **both are compiled**.

No full regression rerun, notebook execution, or documentation build is claimed:
production code and user documentation are unchanged. Peak memory and cold-start
compilation were not measured. The existing several-fold gap remains. Further
work should target the number and cost of pattern-wise pruning operations or the
fitting algorithm, rather than assume fewer matrix constructions alone imply
faster searches.
