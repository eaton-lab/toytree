# Optional coordinate branch fitting

Subsequent buffer reuse and compiled edge preparation are measured separately in
[the preparation study](../coordinate_preparation). The timings below describe
the initial backend implementation.

`TOYTREE_BRANCH_BACKEND=coordinate` selects compiled scalar branch optimization
for fixed models on unrooted binary trees. The default remains `scipy`; install
`toytree[acceleration]` for the opt-in. Set `TOYTREE_PRUNING_BACKEND=numba` to
accelerate the independent full-tree checks too. Public signatures are unchanged.

Directional likelihoods are cached and invalidated after each edge change.
Reversible eigenbasis coefficients make repeated scalar objectives cheap; a
positive-state calculation handles cancellation near zero. Scalar first and
second derivatives support bounded Newton proposals with backtracking. A
rounding-floor rule accepts a descent proposal only with a smaller absolute
score and an objective difference within eight machine epsilons. This does not
relax public acceptance criteria.

The public fitter still checks finite-difference derivatives, projected
stationarity, nearby improvements, and objective worsening. Coordinate sweeps
use a stricter internal score threshold (at most 1e-6). Rooted/grouped edges,
unary nodes, polytomies, and joint substitution-parameter fits use the general
solver. A coordinate attempt that exhausts its sweeps is recorded before
fallback; a candidate that fails independent verification is never accepted.
First-call compiler costs and additional directional-cache memory remain.

## Complete searches

`benchmark.py` uses fresh processes, a small warm-up, three alternating paired
runs, single numerical threads, and a five-minute process limit. Both modes use
compiled pruning and local NNI; only the branch optimizer changes. Inputs,
search budgets and estimation settings come from `../empirical_search/study.py`.

| Dataset | SciPy branch fitter median | Coordinate median |
| --- | ---: | ---: |
| woodmouse | 1.814 s | 1.772 s |
| laurasiatherian | 13.131 s | 12.793 s |

These 2–3% differences are small relative to overlapping run ranges; they do
**not** establish a reliable complete-search improvement. `check.py` rescored
all 12 endpoints with the frozen NumPy reference and checked identical topology,
likelihood (1e-7 absolute), proposal/refit counts, stopping reasons, and audit
flags. Woodmouse exhausted its 30-refit budget; the mammal search stopped at a
coordinate stall. Neither result establishes a global optimum. See `runs/`
and `summary.json` for individual results, memory and timing variability.

## Complete fixed-model fits

| Tips / sites | SciPy median | Coordinate median | Speedup | Earlier matched phangorn median |
| --- | ---: | ---: | ---: | ---: |
| 30 / 2,000 | 0.341 s | 0.187 s | 1.83× | 0.044 s |
| 100 / 2,000 | 2.688 s | 0.948 s | 2.84× | 0.179 s |
| 300 / 2,000 | 38.076 s | 3.313 s | 11.49× | 0.516 s |

`fixed-summary.json` reports all ranges and independent rescoring errors.
The largest fitted likelihood difference between modes was 1.892e-10; the frozen
NumPy implementation reproduced every saved score within 1e-7. All outputs
passed the public derivative and optimality checks and retained input topology.
The phangorn timings are the earlier matched fixed-HKY runs in
[`../direct_branch/phangorn.tsv`](../direct_branch/phangorn.tsv), not newly timed
runs in this study. Their inputs, fixed model and independently checked endpoints
are documented there. The coordinate backend remains about 6.4× slower at 300
tips; fixed-model fitting is not complete topology search or joint estimation.

Fresh-process 300-tip peak resident memory was **400.3 MiB** with the coordinate
backend versus **374.2 MiB** with SciPy (about 7% more), including the selected
backend's compiler/runtime and a small warm-up. `memory-*.json` records these
measurements; this is lower than the separate prototype's memory use because
the integrated fitter reuses its prepared context.

## Reproduction

Run from the repository root with `OPENBLAS_NUM_THREADS=1`,
`OMP_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`:

```bash
python -m validation.coordinate_backend.benchmark
python -m validation.coordinate_backend.check
python -m validation.coordinate_backend.fixed
python -m validation.coordinate_backend.check_fixed
python -m validation.coordinate_backend.memory scipy
python -m validation.coordinate_backend.memory coordinate
python -m validation.coordinate_backend.check_kernel
python -m validation.coordinate_backend.check_updates
python -m validation.coordinate_backend.profile_search
```

`fixed.py` compares complete public fits on the stored 30/100/300-tip,
2,000-site HKY datasets from `../direct_branch/inputs`. It warms both modes,
alternates three repetitions, and retains independently checked endpoints.
`memory.py` runs separately for each mode in a fresh process. Profiling runs
include profiler overhead and are not used as benchmark timings.

The earlier prototype's broader 72-case model/shape/ambiguity study and
rounding-floor experiment are retained in `../coordinate_roundoff`; prototype
timings must not be substituted for integrated public-fit measurements.

## Remaining search costs

`profile-search.txt` profiles the warmed laurasiatherian search with the opt-in.
Its 11.7-second profiled run spent approximately 5.45 seconds in 76 fixed-model
refits, 3.57 seconds fitting 272 local NNI candidates, and 2.19 seconds in three
joint parameter fits. These enclosing stages are more useful than adding the
nested function times. Coordinate sweep preparation alone included 1.53 seconds
in edge-data preparation and 1.15 seconds building directional messages; Python
orchestration and allocations remain significant even when scalar evaluations
are compiled. Profiling overhead and timing variability mean this run is not a
replacement for the three-repeat benchmark.

The next target is therefore cached local NNI fitting and branch-sweep
orchestration: keep directional buffers and traversal plans in reusable arrays,
reduce repeated small allocations, and test a compiled local optimizer while
preserving full-refit and independent acceptance gates. Simply compiling one
more pruning formula or increasing search budgets will not remove these costs.
Joint parameter fitting remains a separate optimization target. Neither this
backend nor the current full-search results achieve phangorn parity.

## Numerical and regression checks

The production kernels passed 360 scalar objective/gradient comparisons against
frozen NumPy pruning, finite-difference curvature checks, and 180 arbitrary edge
changes designed to expose stale directional messages. The 28 focused public
backend tests cover all six models, rate mixtures, independent ownership,
structure fallbacks, false-success rejection, missing dependencies, joint-fit
routing, zero starts and upper bounds. They pass with both default and compiled
pruning.

The compiled inference suite passed 2,130 tests with one intentional skip before
the final three routing/boundary tests were added. The subsequent default
inference/core/distance/rooting run passed 2,623 tests with one intentional skip
and exposed one error in a new test fixture (missing required HKY frequencies).
After correcting that fixture, all 28 backend tests passed again with both
backend configurations. No production numerical failure remains; full run and
rerun counts are recorded separately in `regressions.json` rather than implying
a single all-green run after the fixture correction. The expected constrained-fit
warning remains visible. Relevant files pass Ruff.

The tutorial prose and changelog were published, retaining verified notebook
outputs because no example code changed. The documentation build and desktop /
620-pixel layout inspections passed.
