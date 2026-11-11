# NNI state, optional compilation, and public move compatibility

This pass separates repeated inference proposals from public tree editing.
`NNIState` owns adjacency and length arrays with stable logical IDs. A local
proposal changes six rows in a reversible transaction. Rejection and exceptions
restore those rows and their version; committed changes invalidate descriptors
and directional likelihood caches. Proposals do not create Nodes or run
`ToyTree._update`. Materialization constructs one valid tree with one global
update, independently copied tip data, and cleared internal metadata.

This is a boundary between local scoring and verified full fits, not an entirely
array-based global optimizer. Full branch and parameter fits still use ToyTrees,
full pruning, and independent derivative/likelihood checks. Directional messages
are rebuilt after accepted global changes; this pass does not claim incremental
message updates across global refits.

The default NumPy local evaluator batches five transition calculations. Install
`toytree[acceleration]` and set `TOYTREE_NNI_BACKEND=numba` to select the optional
serial compiled local likelihood/gradient kernel. No fast-math, parallelism,
precision reduction, tolerance relaxation, or automatic backend selection is
used. The compiled kernel reads the four existing message arrays without
retaining a packed copy per candidate. Missing optional support raises when explicitly requested. Cold compilation
cost is excluded from warm timing; see the preceding compiled-likelihood study
for cold-start measurements. Whole-tree pruning is not compiled in production.

Public `mod.move_nni_n(mode="walk")` samples the historical neighbor index directly
instead of constructing all neighbors first. It copies once per walk and retains
a global update after each move, plus the atomic commit update for in-place calls.
The single-move and neighbor iterator share a smaller rewiring operation. The
changed internal node is replaced with cleared support/metadata as before;
unaffected nodes retain their features. Exact-distance sampling still enumerates
its neighborhood. SPR is unchanged.

## Reproduction

From the repository root, with the optional extra installed:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m validation.nni_engine.benchmark --local-only
# Run each walk size in a fresh process (30, 100, 300, or 500).
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m validation.nni_engine.benchmark --walk-size=500
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m validation.nni_engine.search_benchmark
```

Each measured case has one warm-up and three repetitions. The two scripts run
sequentially, separately from regression tests. `local_results.json` and `walk-500.json` contain timings, dimensions,
Python/NumPy versions, and thread settings. The first three isolated walk cases
are retained in `isolated_walk_results.json`; its 500-tip case was terminated
before completion and rerun separately. `results.json` is the exploratory run
that overlapped regression testing and is not used for the reported comparison. `search_results.json`
contains complete outcomes, fitted models, endpoints, warnings, histories and
independent rescoring for the empirical comparison. The empirical input and
provenance are in `../empirical_search/`. The archived reference modules preserve
the prechange algorithms for tests only; they do not register public mod methods.
Package versions are saved in `environment.json`. These are elapsed-time comparisons on one development machine, not universal
performance guarantees or a comparison with phangorn.

## Verification

- 2,494 inference, core, distance, and NNI/rearrangement tests passed; one existing
  alien-tree test is intentionally skipped pending redesign. The two warnings
  are expected deprecated-parsimony compatibility warnings.
- An additional 127 state/backend and rooting checks passed after eliminating
  packed message copies.
- 145 fixed-model, joint, and resumed-search tests passed with Numba explicitly
  enabled, including independent numerical derivative checks.
- New differential tests compare every local alternative for all six reversible
  nucleotide families, invariant/discrete-gamma mixtures, and both likelihood
  ambiguity policies. Scores and gradients use existing numerical tolerances;
  each materialized candidate is independently rescored by full pruning.
- Rooted/unrooted seeded public walks match ordered node signatures, distances,
  names and supports. Ownership, feature aliases, copied cross-node references,
  global update counts and injected atomic failures are checked explicitly.
- Array trials reject stale/foreign descriptors, restore bytes on exceptions,
  and require no node creation, tree copying or updating. Committing a change,
  changing lengths/model/mixture, or explicit invalidation rejects stale caches.
- The tutorial change is prose only: saved verified examples were retained,
  republished, and the documentation rebuilt. The added instructions were
  inspected at desktop and 620-pixel widths.

## Measured results

Median elapsed times from three warm repetitions; lower is better.

### Public five-step NNI walks

| Taxa | Before (s) | After (s) |
|---:|---:|---:|
| 30 | 0.062952 | 0.000478 |
| 100 | 0.896937 | 0.001205 |
| 300 | 9.224454 | 0.004282 |
| 500 | 25.502143 | 0.007085 |

The large gain comes from eliminating enumeration and copies of unused trees,
not from a faster global update. The new walk still updates after every move.

### One hundred local likelihood-and-gradient evaluations

| Taxa × sites | Before (s) | NumPy (s) | Numba (s) |
|---|---:|---:|---:|
| 30 × 1000 | 0.059832 | 0.048132 | 0.031400 |
| 100 × 2000 | 0.090008 | 0.074460 | 0.053121 |

These random alignments retain many distinct patterns. Numba reads the existing
message arrays directly, trading some speed relative to a packed prototype for
bounded candidate memory. Cache construction and full refitting are excluded
from this local measurement.

### Full empirical search

Woodmouse, 15 taxa × 965 sites, fixed budgets of 100 proposals and 30 full fits,
HKY85 joint fitting. Every run used 72 proposals and 30 fits, reached the same
topology, and stopped at `max_refits` with `complete=False` and no numerical errors.
The independently recomputed likelihoods agree within 1e-7 (approximately
−1758.48051004223). This remains an unfinished search.

| Backend | Median (s) | Change from before |
|---|---:|---:|
| before | 5.447 | +0.0% |
| numpy | 5.901 | +8.3% |
| numba | 5.766 | +5.8% |

Neither backend improved whole-search time in this comparison. NumPy was about
8% slower and Numba about 6% slower than the frozen local implementation; the
Numba result was only slightly faster than the new NumPy path. These modest
differences include process timing variability and state-management overhead.
They do not support an end-to-end speedup claim. The earlier compiled prototype
study is a separate experiment, not a replacement for these measurements.

The array state supplies safe reversible edits and a foundation for further
optimization, while full branch/parameter refits remain the limiting workload.
Next, profile and optimize full refitting without relaxing its independent
checks; benchmark complete searches again before changing the default backend.

Regression commands (single-thread BLAS settings as above):

```bash
python -m pytest tests/infer tests/mod/test_tree_move.py \
  tests/mod/test_rearrangement_audit.py tests/mod/test_nni_fast_walk.py \
  tests/core tests/distance -q
python -m pytest tests/infer/test_nni_engine.py \
  tests/mod/test_root_unroot.py tests/mod/test_rooting_hardening.py -q
TOYTREE_NNI_BACKEND=numba python -m pytest tests/infer/test_sequence_search.py \
  tests/infer/test_sequence_joint_search.py tests/infer/test_sequence_resume.py -q
```
