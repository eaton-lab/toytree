# Compatible NNI batching: implementation, quality, and phangorn comparison

## Implementation and safety

`TOYTREE_NNI_BATCHING=compatible` explicitly enables the experimental scheduler;
`off` remains the default. It works independently of the evaluator and screening
settings, with no public signature or dependency changes.

After the usual neighborhood scan, improving candidates are sorted by local
likelihood using the existing stable tie order. A greedy batch contains only moves
whose six touched adjacency rows (two centers and four component roots) are
disjoint. This is conservative compatibility, not an assertion of statistical
independence. Local likelihood gains are **never summed**.

A new array-state transaction validates every move before mutation, applies the
compatible edits, and materializes one independent tree. It always restores the
original adjacency, lengths, version and trial flag, including exceptions during
partial application or materialization. The actual combined tree receives a fresh
whole-tree score and must improve on the incumbent before a full branch refit.
The refit receives the existing independent likelihood check and cannot reduce
the combined candidate's likelihood beyond the existing tolerance. Only a verified
improvement becomes the incumbent.

Rejected batches leave the best tree intact. Numerical failures retain a warning
and fall back to ordinary single moves if the remaining budget allows. Failed
refits count toward `max_refits`; finite non-improving prefit scores do not consume
a refit. Accepted history rows use `accepted_batch`, sharing the combined verified
and refitted scores. `accepted_moves` counts component moves; `full_refits` counts
actual fits, not duplicated history rows. Terminal `verify_neighbors=True` audits
retain their complete refit requirements and budget semantics.

## Empirical paired measurements

Both modes use the existing compiled pruning/NNI/coordinate backends and
`TOYTREE_NNI_STRATEGY=screen`. Five paired measured repetitions follow two warm-ups,
with BLAS threads fixed to one. Timings exclude parsing, starting-tree construction
and external verification, but include all internal fitting and verification.
Instrumentation and regression tests run separately from timing.

| Joint HKY workload | Batching off | Compatible batches | Fresh phangorn |
| --- | ---: | ---: | ---: |
| Woodmouse, 15 taxa × 965 sites | 0.331 s | 0.329 s | 0.042 s |
| Mammals, 20 taxa × 3,179 sites | 1.873 s | 1.344 s | 0.250 s |

Mammals is **28.2% faster**, reducing the remaining gap from 7.49× to **5.38×**.
Its proposal count falls from 272 to 170 and full fits from 11 to 8. Woodmouse has
no compatible improving batch and retains 72 proposals and six fits; its small
runtime difference is not treated as a speedup. Its remaining gap is 7.82×.

The initial pilot had unstable woodmouse timings and is retained as `pilot.json`.
It is not used for headline estimates. The repeat uses more warm-ups and measured
pairs. No claim of parity, universal speedup, cold-start improvement or memory
reduction is made.

R uses phangorn 2.12.1, identical input topologies and path lengths, estimated HKY
base frequencies, constant rates, and includes `pml` initialization plus
`optim.pml` in its timer. The fit/control policies still differ; this is a
matched-input/model comparison, not identical work. The six R endpoints were
independently rescored, and their final topologies match ToyTree. Source/session
snapshots and separate R call counts are retained. R emitted the host's existing
nonfatal `timedatectl` warning.

## Simulated workloads and quality

Three paired measured repetitions after warm-up, 1,000 sites, fixed HKY, starting
from three NNI walk moves away from the generating tree:

| Case | Batching off | Compatible batches | Proposals off → batched |
| --- | ---: | ---: | ---: |
| 30 tips, seed 11 | 0.586 s | 0.443 s | 216 → 162 |
| 30 tips, seed 19, gamma rates | 2.199 s | 1.693 s | 216 → 162 |
| 100 tips, seed 23 | 2.413 s | 1.410 s | 776 → 388 |

These are 24%, 23%, and 42% reductions. Each pair recovered the generating
topology (RF=0), and likelihoods match within 1e-7.

The 100-tip seed-11 case has unchanged work (388 proposals, two fits) and no
compatible batch. Initial medians were 1.332 versus 1.442 seconds with timing
variability. A dedicated repeat with two warm-ups and five measured pairs gave
1.048 versus 1.049 seconds, consistent with negligible scheduler overhead rather
than a repeatable regression. Both raw runs are retained (`scaling.json` and
`control.json`); neither is presented as a benefit.

Six additional short, noisy datasets use 30 tips, 300 sites, unequal branch
lengths, GTR plus gamma, and distance-inferred starts. They test trajectory changes
rather than merely exact recovery on easy data. Batched and single-move searches
reached identical topologies, with total log-likelihood differences below 2e-10.
RF errors against the generating tree were 8, 10, 2, 6, 12, and 8 in both modes.
Five cases accepted batches; one did not. These results show no quality loss in
this sample, not that batching always preserves the selected local optimum.

`check.py` rescores 20 empirical ToyTree, six R, and 24 simulated endpoints with the
frozen NumPy likelihood implementation. `quality.py` independently rescores the
12 noisy endpoints. All agree with the reported scores within 1e-7, without
changing verification tolerances. Paired topology, stopping metadata, unchanged
input state, and matching R starting distances are also checked.

## Tests and reproduction

Transaction tests compare batched output to separate committed moves, checking
pairwise paths, tips and parent links. Failure tests cover overlap, stale input,
invalid lengths, nested transactions, injected partial-application failures,
nonfinite combined scores, failed/refuted refits, rollback, and exhausted budgets.
Both checked and screened optimization strategies are exercised. A terminal audit
test requires every neighbor in the final scan to have an actual refit score.

Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`, then run these
sequentially:

- `python -m validation.compatible_nni.benchmark`
- `python -m validation.compatible_nni.scaling`
- `python -m validation.compatible_nni.control`
- `python -m validation.compatible_nni.quality`
- `Rscript validation/compatible_nni/reference.R`
- `python -m validation.compatible_nni.check`

Ordinary tests do not require R. Instrumented runs are diagnostic; their nested
times are not additive. Public APIs/defaults and the optional acceleration policy
are unchanged. This opt-in scheduler can alter search trajectories on other data;
models, sizes and seeds here do not establish a general accuracy guarantee.

## Remaining gap

Batching removes redundant scans/refits on multi-move cases but does not address
Woodmouse's remaining fixed overhead. The mammal proposal count now matches the
170 quartet calls observed in the earlier phangorn trace, but the routines and
remaining numerical work are not identical. Next comparisons should isolate
branch/model fitting and verification costs at these lower proposal counts,
rather than attribute the remaining 5–8× gap to interpreter overhead alone.

## Final checks

The accelerated inference/core/distance/rooting selection passed **2,741 tests**;
the default inference suite, including the expanded batch-failure cases, passed
**2,254 tests**. Each has one intentional alien-tree skip and three existing
warnings. The initial focused selection passed 167 tests, and the final expanded
batch-policy selection passed 13 tests. Ruff passed. Counts, versions, and source
hashes are saved in `regressions.json` and `environment.json`.

The canonical search notebook received prose-only updates; its previously verified
example outputs were retained. Publication and an isolated full documentation build
passed. The rendered HTML contains the batching heading, configuration value, and
validation link. No figures changed and no live browser inspection was performed.
