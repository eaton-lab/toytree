# Reusable full-pruning workspace and optional compiled evaluation

The target is faster complete refits and searches without weakening numerical
acceptance. NumPy remains the default. Install the existing `acceleration` extra
and set `TOYTREE_PRUNING_BACKEND=numba` to opt in. This setting is separate from
`TOYTREE_NNI_BACKEND`: all performance comparisons here hold local NNI scoring at
NumPy to isolate the full-pruning change. Public signatures and return schemas
are unchanged.

## Why this implementation

The fresh baseline profiles place full refits at about 5.0 of 6.7 seconds of the
profiled woodmouse search and 19.1 of 28.9 seconds of the larger mammal search.
Category pruning accounts for 3.3 and 15.2 seconds, respectively. Repeated
four-state normalization is substantial within that work. These are overlapping
cumulative times, not additive fractions. Preparation, copying, and reindexing
were not the principal targets in these profiles.

The earlier compiled experiment traversed sites first and wrote into saved
node-by-site arrays with poor locality. The new kernel traverses nodes and then
contiguous site patterns. Topology arrays, outside likelihoods, prefix products,
and suffix scratch are allocated once per context and reused. Site outputs and
returned gradients remain independently allocated, so subsequent evaluations
cannot overwrite values retained by the optimizer.

The kernel performs scaled forward pruning and reverse branch scoring. For
model gradients it accumulates edge transition sensitivities; checked spectral
Frechet derivatives and their model-coordinate contraction retain NumPy. Model
and rate changes always supply fresh transitions and probabilities: working
storage is reused, not cached scores keyed to stale parameters. No cross-fit
alignment cache or change to the optimizer was necessary for the observed gains.

Every evaluation still updates the forward partial/log-scale buffers consumed
by independent edge probes. Both captured category states and the bounded-cache
two-pass mixture path are supported, as are unknown sites, invariant categories,
unary nodes, multifurcations, zero lengths and root stems. Serial compilation
uses `fastmath=False`; floating-point precision, convergence thresholds, numerical
derivative checks, line-search fallbacks, and search acceptance are unchanged.

## Measured complete workloads

Three warmed repetitions per backend, alternating backend order, each in a fresh
process with single-thread BLAS settings. Every worker is capped at five minutes.
Library imports and explicit warm-up are outside the elapsed workload timing.
Peak RSS includes imports and warm-up; it is the process high-water mark, not
just working arrays. This was shared development hardware, not a dedicated
benchmark machine. Raw durations and host loads are retained in `runs/`.

| Workload | NumPy median (s) | Compiled median (s) | Reduction | NumPy / compiled peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Woodmouse search: 15 × 965 | 4.765 | 2.805 | 41.1% | 127.3 / 217.4 |
| Mammal search: 20 × 3,179 | 29.619 | 20.189 | 31.8% | 142.0 / 232.6 |
| Joint HKY85 fit, four gamma categories: 30 × 2,000 | 7.500 | 3.988 | 46.8% | 156.1 / 247.2 |
| Fixed-model length fit: 100 × 2,000 | 4.744 | 2.641 | 44.3% | 180.5 / 277.2 |

The 20% complete-search target is met on both empirical cases. All repetitions
retain the same final topology, stopping/completion and verification flags,
proposal and refit counts, and likelihood within 1e-7. The woodmouse search
remains incomplete at its 30-fit limit (72 proposals); the mammal case completes
its coordinate-wise local check (272 proposals, 79 fits). Completion is not a
global-optimum claim. The gamma fit also preserves its optimizer iteration and
evaluation counts. Numerical checks were not skipped to obtain these timings.

The compiled processes use roughly 90–97 MiB more peak memory here, including
the optional runtime and reusable buffers. Thus the speed gain is not a memory
reduction. First-use compilation and cache loading also cost time. These are
reasons to keep the backend opt-in, particularly for short, isolated analyses.
The small `pilot.json` kernel batches support the choice of implementation but
are exploratory single timings, not the acceptance comparisons above.

## Independent validation

`reference.py` freezes the prechange NumPy pruning class. New differential tests
compare six model families, both ambiguity policies, five tree shapes (including singleton and two-tip trees), and
homogeneous, invariant and discrete-gamma mixtures. They deliberately poison
scratch storage and internal forward states between evaluations, vary lengths
and models, and force both cached and uncached mixture paths. Buffer identities
must remain stable, and source trees remain unchanged. Existing numerical
finite-difference and external-reference tests are retained.

`check_results.py` reconstructs every saved endpoint and rescores it with the
frozen NumPy evaluator, independent of the selected production backend. All 24
records pass. It also checks topology, stopping/work counts and named tip-to-tip
path lengths against each corresponding NumPy run. Undefined or failed outcomes
would be recorded rather than counted as speedups. `independent_checks.json`
retains the differences.

## Reproduction

Run from the repository root in an environment with the optional extra:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.pruning_workspace.profile --backend numpy --label current-numpy
python -m validation.pruning_workspace.profile --backend numba --label current-numba
python -m validation.pruning_workspace.pilot
python -m validation.pruning_workspace.benchmark --case woodmouse
python -m validation.pruning_workspace.benchmark --case laurasiatherian
python -m validation.pruning_workspace.benchmark --case gamma30
python -m validation.pruning_workspace.benchmark --case fit100
python -m validation.pruning_workspace.check_results
```

The benchmark skips existing records; use a separate copy/output directory for a
new study. Empirical data, selection and provenance remain in
`validation/empirical_search`. Simulated fit inputs are generated in the worker
with fixed seeds and regenerated independently for reference rescoring.

No default-backend switch, new substitution model, approximate search, or
parallel execution is introduced. The next performance decision should use the
after-profile and measured complete workflows, rather than assuming that another
local kernel speedup will have the same effect.

## Regression and publication checks

The default inference/core/distance/rooting run passed 2,505 tests, with one
previously disabled alien-tree test skipped. The final expanded workspace suite
passes 182 cases. The final inference run with both compiled backends enabled
passes 2,087 tests, with the same one disabled test skipped and two existing
warnings. The historical exact-arithmetic tests explicitly use NumPy in that
run; the new differential suite exercises compiled pruning. The initial compiled run exposed historical tests requiring
bitwise NumPy values and exact work counts; those tests now explicitly select
NumPy, without changing their assertions. Separate compiled differential tests
check likelihoods at absolute tolerance 1e-11 and scores at the existing gradient
tolerances. A saved optimizer-fallback regression now runs both backends and
checks their independently verified stationary solutions: NumPy takes three
stages, compiled arithmetic takes two. This is not a promise of identical
optimizer trajectories on arbitrary data. A feature-copy test also assumed
multi-query node return order; explicit name lookups remove that flaky assumption.
No production numerical tolerance or optimizer control was changed.

Prose-only notebook changes were published using their existing executed outputs.
The isolated documentation build passed; the new guidance was inspected at
desktop and 620-pixel widths. `environment.json` records versions, thread settings
and kernel source hashes.

The after-profiles are attribution aids, not acceptance timings (profiling ran
alongside regression work). With local proposals kept on NumPy, the larger search
still spends substantial time in local edge evaluation and full fits. The next
measurement should combine both optional backends on the same complete searches,
including cold startup. Do not infer that their separate speedups multiply, or
that these limited empirical workloads establish parity with phangorn.
