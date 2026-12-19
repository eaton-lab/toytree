# Depth-safe tree copying

## Implementation and ownership

`ToyTree.copy()`, `Node.copy()`, Python `copy.deepcopy`, and `MultiTree.copy()`
use an iterative node-graph copier. Structural allocation and reconnection take
linear time and memory; constructors and `_update()` are not invoked. Stored
indices, child order, cached heights/coordinates, and root stems are preserved.

One memo spans nodes, tree attributes, API wrappers, and custom features. Mutable
features are independent of their originals, while references shared within the
original remain shared within the copy. Features pointing to nodes or the owning
tree point to the corresponding copies. Compatible subclass dictionaries and
slots are copied without invoking constructors.

`node.copy()` copies its connected component and returns that particular node's
copy, even when unindexed nodes have identical names. `node.copy(detach=True)`
returns the descendant subtree with the copied focal node's parent set to None.
It never mutates the original. Features referencing objects outside the subtree
retain normal deepcopy semantics and can bring those objects into the copy.
Exceptions from feature copying propagate without changing structural pointers
in the original. This does not protect against user-defined feature code that
itself mutates the source.

Depth safety applies to structural edges, not arbitrarily nested Python feature
containers or custom serialization/deepcopy behavior. Recursion limits are not
changed. No new dependency or public parameter was introduced.

## Reproduction

Use the same checkout and Python environment, with one BLAS thread:

```sh
OPENBLAS_NUM_THREADS=1 python validation/tree_copy/benchmark.py validation/tree_copy/before.json --legacy
OPENBLAS_NUM_THREADS=1 python validation/tree_copy/benchmark.py validation/tree_copy/after.json
OPENBLAS_NUM_THREADS=1 python validation/tree_copy/workloads.py
```

The legacy mode removes the new deepcopy hooks in its own process, restoring the
previous general-purpose deepcopy behavior. The workload baseline also restores
the former Node.copy implementation. These changes are process-local and do not
modify source files. Inputs use seed 41 where random; construction is excluded
from timings. No benchmark runs concurrently with the regression suite.

`before.json` and `after.json` contain warm-up plus five measured-copy timings
for balanced, random, and comb trees at 30, 100, 500, 1,000, and 10,000 tips,
with and without shared mutable array/container features. Default recursion
limit is 1,000. The baseline fails on 500+ tip comb trees; all new copies finish.
Ordinary 100–1,000-tip baseline-success cases improve by roughly 57–69%.
The 1,000-tip comb copy takes 4.91 ms and 10,000 tips take 67.33 ms; allocation
and garbage collection affect scaling, so these are not universal runtime claims.

`workloads.json` uses three fresh processes per implementation/workload, each
with a warm-up and five measured repetitions. The table uses medians across
process medians. Trees have 100 tips except the 10,000-tip memory workload;
MultiTrees contain five trees. RSS is Linux peak process memory, including
imports, input construction, garbage collection, and warm-up, not isolated copy
allocation. Adding a real deepcopy hook also avoids unnecessary lazy imports
triggered by the previous missing-method probe; this contributes to RSS changes.

| Workload | Before ms | After ms | Runtime reduction | Before / after peak MiB |
|---|---:|---:|---:|---:|
| memory | 210.089 | 79.197 | 62.3% | 133.8 / 63.4 |
| copy | 1.320 | 0.517 | 60.9% | 99.8 / 35.7 |
| node | 1.355 | 0.416 | 69.3% | 36.0 / 35.5 |
| detach | 0.980 | 0.352 | 64.1% | 35.9 / 35.3 |
| multitree | 7.383 | 2.952 | 60.0% | 101.5 / 36.9 |
| relabel | 1.584 | 0.647 | 59.2% | 99.9 / 35.6 |
| data | 1.626 | 0.693 | 57.4% | 99.9 / 68.4 |
| prune | 4.769 | 3.103 | 34.9% | 100.0 / 35.8 |
| root | 2.197 | 1.311 | 40.3% | 99.9 / 99.5 |
| fit | 51.968 | 55.515 | -6.8% | 127.6 / 98.9 |

The 25% ordinary-copy runtime target is exceeded. No measured workload regresses
by more than 10%. Fitting is dominated by solver work: its observed 6.8% slowdown
is reported without claiming an end-to-end improvement. These measurements are
machine-specific and do not establish general inference memory savings.

## Validation

`tests/core/test_copy_graph.py` covers deep balanced/random/comb trees, singleton,
unary and multifurcating nodes, direct deepcopy, connected/detached copying,
source preservation on failure, duplicate names and unassigned indices, mutable
arrays, shared and cyclic features, node/tree references, caller memo entries,
API ownership, subclass slots, root stems, metadata, cached state, and MultiTree
aliasing. It explicitly prevents constructor/update calls in a regression test.

The broad regression command was:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/core tests/mod tests/infer tests/distance tests/drawing tests/data tests/io -q
```

It passed 2,705 tests with one skip and two failures. Both failures were separately
reproduced with the legacy copier: `test_node_height` and the Time Trees release
status documentation check expecting the phrase `Compatibility only`. Three
additional focused tests added afterward bring the focused copy suite to 19
passing tests. The skipped alien-tree tests remain intentionally disabled.

The formerly failing 500-tip comb least-squares fit now completes. `comb-fit.json`
records solver success and independent optimality checks: RMSE 2.33e-11, maximum
absolute error 9.22e-10, and optimality violation 4.06e-13 (tolerance 1e-9).
Its elapsed time includes concurrent regression activity and is a correctness
record, not a performance comparison. Existing unrelated failures were not edited.
