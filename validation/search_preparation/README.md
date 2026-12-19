# Combined acceleration and reusable search observations

This pass measures both optional compiled backends together and removes repeated
alignment compression from full refits. Public signatures, defaults, budgets,
optimizer controls, and numerical verification are unchanged. NumPy remains the
default. Both `TOYTREE_PRUNING_BACKEND=numba` and `TOYTREE_NNI_BACKEND=numba` may be
set together with the optional acceleration extra installed.

## Implementation and boundaries

A private prepared alignment now retains compressed observations per ambiguity
policy. Its canonical pattern set is reordered to the current tip order using a
lexicographic permutation of unique patterns, rather than sorting all sites on
every refit. The inverse mapping and counts retain exactly the ordering produced
by the original `np.unique` call. Only the last reordered view per policy is
retained, so candidate topology count cannot grow this cache without bound.

Cached arrays are read-only. Topology, model probabilities, forward and reverse
likelihood buffers, and all numerical checks remain local to each context.
Nested searches retain the prepared object; removing no columns preserves it.
Actual site selection or bootstrap resampling creates fresh pattern caches,
including selections with repeated columns. There is no global cache, retained
fit result, reused verification verdict, or change to candidate selection.

We have not introduced incremental branch optimization or skipped full-neighbor
refits. Those alter optimizer trajectories and require a separate controlled
study; this pass removes repeated preparation without changing search work.

## Complete-search measurements

Three configurations, each with three interleaved fresh-process runs per dataset:

| Configuration | Woodmouse (s) | Mammals (s) |
|---|---:|---:|
| Compiled pruning, NumPy local NNI, uncached compression | 3.242 | 20.015 |
| Both compiled backends, uncached compression | 3.052 | 17.183 |
| Both compiled backends and prepared pattern reuse | 2.887 | 16.794 |

Combined compilation plus reuse reduces median runtime by 11.0% and 16.1%
relative to compiled pruning alone in this run. The incremental median reduction
from reuse is 5.4% and 2.3%; these small whole-search differences should not be
interpreted as precise predictions. Durations vary substantially on the shared
host (all repetitions are in `summary.json` and `runs/`). Peak process RSS is
about 217 MiB for woodmouse and 233 MiB for mammals with both backends and reuse,
including imports and warm-up. This is not an out-of-core implementation.

Every worker runs a complete woodmouse warm-up before measurement. Its reported
`warm_seconds` includes that search, loading, and any needed compilation; it is
not a measurement of compiler cost alone or a clean-cache startup benchmark.
A separate one-run fresh-cache check (`cold.json`) took 6.10 s for the first
woodmouse search, including compilation, versus 2.44 s for its warmed repeat.
Imports precede this timer; this is an illustrative first-use comparison, not a
three-repetition median or isolated JIT time. Workers have a five-minute limit
and use single-thread BLAS settings. The parent
batch was interrupted after 17 saved outcomes and resumed for the final missing
run; no saved outcome was overwritten. The uncached comparison disables the
new pattern helper in the worker, retaining full-site compression on each call.

All 18 endpoints are independently rescored with the frozen preoptimization
NumPy pruning implementation. Likelihood agreement is required within 1e-7;
topology, stopping/completion flags, proposal and refit counts, and neighborhood
verification flags must match. All pass: woodmouse retains 72 proposals and
30 refits (budget-limited), mammals 272 proposals and 79 refits (coordinate stall).
Neither endpoint is a claim of global optimality.

## Isolated preparation

Three batches of ten repeated contexts, outside the search timings:

| Dimensions | Public Alignment preparation | Reused prepared context |
|---|---:|---:|
| 30 taxa × 2,000 sites | 3.28 ms | 0.925 ms |
| 100 taxa × 10,000 sites | 38.36 ms | 15.82 ms |

This comparison includes the public input's encoding cost as well as pattern
compression. It measures context preparation, not full likelihood optimization.
Working likelihood buffers are still allocated separately. Tests also directly
count compression calls: one per policy across all tested tip permutations,
with a fresh call required after resampling.

## phangorn comparison correction

`reference.R` explicitly selects `statefreq="estimated"`, unlike the earlier
empirical-frequency reference. The saved medians are 0.040 s and 0.264 s, with
scores -1758.48054417472 and -26738.7266238642. These corrected R endpoints were
independently rescored by ToyTree to within 4e-11. Different optimization and
neighborhood-verification work still prevent a pure language/kernel comparison.
ToyTree remains much slower overall; modest preparation savings do not close
that gap. R timings were collected before this batch, not interleaved with it.

## Verification and reproduction

New tests independently compare exact patterns, inverse indices, counts and
observation totals across all taxon permutations, ambiguity policies and repeated
site selections. They verify bounded caches, read-only storage, separate mutable
likelihood buffers, and identical scores/gradients under changed models and tip
orders with both backends. Existing bootstrap, optimizer, search-budget,
independent-gradient, and external-reference regressions remain in place.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m validation.search_preparation.benchmark
python -m validation.search_preparation.check
python -m validation.search_preparation.cold
python -m validation.search_preparation.preparation_benchmark
Rscript validation/search_preparation/reference.R
```

The benchmark skips saved files. Use a separate output copy for a new study.
`environment.json` records library versions and a host-load sample. The tutorial
change is prose-only: existing executed outputs were reused, the page republished,
and the isolated documentation build passed.

The next performance experiment should compare incremental branch optimization
with the current full refits under identical budgets, retaining final independent
rescoring and optimality verification. Candidate ranking, stopping behavior and
missed improvements must be measured, not assumed equivalent.

## Final regression outcome

The default inference/core/distance/rooting suite passed 2,583 tests. The inference
suite with both compiled backends passed 2,092 tests. Each run retained the one
previously disabled alien-tree test and two existing warnings. Historical
bitwise-NumPy tests still select NumPy explicitly; compiled differential tests
remain separate. Ruff passed for the changed code and validation scripts.
The new documentation paragraph was inspected at desktop and 620-pixel widths.
