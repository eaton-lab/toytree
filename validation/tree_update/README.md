# Checked updates, rooting, and pruning

## Current pruning contract regression checks

The later collapse/prune CLI work intentionally corrected relative child order
and adopted atomic graph replacement for successful in-place pruning. The
archived `reference.json` and benchmark results below predate those changes;
they remain unchanged as historical performance evidence. They must not define
the current pruning contract: the old deletion algorithm can move a promoted
child behind a sibling, and it retains old Node identities.

`pruning_contract.py` supplies an independent oracle for current regression
tests. It takes the union of original ancestor paths, retains selected nodes,
branch points and the chosen root, and constructs a fresh tree in original
preorder. It does not invoke production pruning or node deletion. The tests
retain exact comparisons of topology, child order, indices, lengths, heights,
and coordinates, refreshing expected caches with the frozen update method.
Hand-derived trees check the oracle's root, stem, and length controls; exhaustive
subsets include internal nodes, unary paths, polytomies, duplicate and empty names.

In-place checks require the same ToyTree object, a new graph whose nodes belong
to that tree, an intact old graph, preserved tip order and pairwise distances,
and rejection of stale Node selectors. Failure checks still require unchanged
input graphs. No production pruning behavior was changed for this correction.

Run the focused regression checks with:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/core/test_update_hardening.py tests/mod/test_prune_hardening.py tests/cli/test_cli_prune.py -q
```

The correction passed all **217 focused tests**. The broader run of
`tests/core tests/mod tests/data tests/io tests/cli` passed **2,943 tests**, with
one opt-in performance benchmark skipped and 14 scientific/preview warnings.
Both HyPhy integration tests ran using the configured local HyPhy executable.
The archived reference retains SHA256
`ee7185c29350f9f7dcbbcb2f5d243af6d07abf222fd857aa87445b1b433fe260`.

## Historical update and pruning optimization

Following the performance review, `_update()` retains only root and parent-link
guards. The visited-node set and per-child type checks were removed. The guards
prevent inconsistent paths and nonterminating cycles before cached values change;
they are not a comprehensive graph validator. Duplicate sibling entries are no
longer detected. Non-Node children fail naturally on attribute access.

`check_reduction.py` compares the original, former full-check, and current
parent-check versions with alternating warmed runs. Run it with:

```sh
OPENBLAS_NUM_THREADS=1 python validation/tree_update/check_reduction.py
```

The final alternating comparison at 10,000 tips measured 7.65 ms (balanced),
10.98 ms (random), and 7.40 ms (comb), versus 10.30, 13.39, and 9.70 ms for the
original implementation. The reduced-check version is 18–26% faster than the
original and 24–29% faster than the full-check version in these workloads.
The final regression run passed 2,880 tests, with one skip and the same two
unrelated failures listed below. The updated focused suite contains 128 cases;
the duplicate-sibling validation test was removed with that check. Documentation
build and lint checks pass.

The following benchmark history records the earlier full-check implementation.
Those timing files are preserved, rather than replaced by measurements of a
different implementation. `full_checks_reference.json` retains that implementation
for the historical recheck script. The general benchmark driver now measures the
current implementation when rerun.

Refresh still does not add a branch-length policy: negative and nonfinite lengths
retain their prior numerical behavior. Root stems do not enter node heights.

The depth-first traversal carries each node's depth alongside it. Reversing the
collected leaf and internal sequences preserves tip order and internal postorder.
Parent checks use identity and remain independent of mutable names and indices.

Root insertion no longer refreshes internally and then immediately refreshes
again in its caller. Rerooting performs the intermediate unroot refresh and final
root refresh; an initially unrooted tree needs only the final refresh. Existing
root placement, edge-feature transfers, and copy/in-place behavior are unchanged.

Pruning resolves selectors once, counts selected descendants in one bottom-up
pass to locate the MRCA, and uses identity-based membership and counters. It
retains the original deletion order, edge-length accumulation, child ordering,
and selected internal nodes. Explicit None checks replace implicit Node length
calculations in deletion and detachment. Exact-name selection uses set membership;
regex selectors still evaluate their expressions. Owned Node selectors normally
use identity-verified index lookup, with an identity-scan fallback for stale indices.

## Reproduce

Run in the project development environment with one BLAS thread:

```sh
OPENBLAS_NUM_THREADS=1 python validation/tree_update/benchmark.py
OPENBLAS_NUM_THREADS=1 python validation/tree_update/profile_phases.py
OPENBLAS_NUM_THREADS=1 python validation/tree_update/recheck_update.py
OPENBLAS_NUM_THREADS=1 python validation/tree_update/recheck_root.py
OPENBLAS_NUM_THREADS=1 python validation/tree_update/wide.py
python validation/tree_update/summarize.py
```

`reference.json` freezes the changed methods before implementation. `reference.py`
restores them only inside a context manager in the measuring/test process, including
all changed dependencies used by the reference prune. It does not revert the
previous copy optimization. Source files are never rewritten during comparisons.

The benchmark records separate fresh-process before/after workloads at 100,
1,000, and 10,000 tips on balanced, random (seed 41), and comb trees. Construction
is outside the timed interval. Each workload has one warm-up and three measured
repetitions. Half-tip pruning uses names; sparse pruning uses approximately ten
Node selectors. Elapsed times, samples, and Linux peak process RSS are saved in
`results.json`; RSS includes imports and construction and is not operation-only
memory. Each subprocess has a 300-second cap covering warm-up and repetitions.
Benchmarks do not overlap regression tests. [Full timing table](measurements.md).

The phase profile is separate from benchmark timing. It compares name, index, and
Node selectors at 1,000 tips; `phases.json` attributes cumulative selection,
copying, deletion, and refresh time. Remaining time includes MRCA calculation and
pruning's own control flow. Profiling overhead means these times must not be
substituted for uninstrumented benchmark results.

At 1,000 tips, half-tip pruning changed from 149.65 to 9.81 ms on random trees and
409.90 to 9.74 ms on comb trees (93.4% and 97.6% lower median runtime). Rooting was
14.8–18.3% faster across these shapes. The 25% pruning target is exceeded.

Checked refresh itself can regress on large trees because it performs structural
checks the reference omitted. `update-recheck.json` alternates warmed timings of
the reference, production checked method, and an in-memory diagnostic version
with checks removed, isolating that cost. The diagnostic version is confined to
the benchmark script and is never exposed by ToyTree. Safety checks are retained
regardless of timing. Large-tree rooting also includes copying and selection, so
removing a refresh does not imply every measured end-to-end case becomes faster.

Wide polytomies still require repeated child-tuple rebuilding in deletion. This
pass intentionally does not batch reconnections or claim linear total pruning
time. A general rewrite of public MRCA methods is also deferred. `wide.json` separately measures half-tip pruning on 1,000- and
10,000-tip star trees.

## Validation

`tests/core/test_update_hardening.py` checks frozen-reference agreement for
indices, child ordering, coordinates, signed lengths, nonfinite behavior,
pruning options, internal/ancestor selections, empty and duplicate queries,
regexes, retained in-place Node identities, and source preservation for failed
queries. Independent path-distance checks verify preserved distances. Malformed
graph checks confirm caches stay unchanged. Rooting tests count refreshes.

The broader regression command is:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest tests/core tests/mod tests/infer tests/distance tests/drawing tests/data tests/io tests/rtree -q
```

It passed 2,868 tests with one skip and two previously confirmed unrelated
failures: `test_node_height` and the Time Trees release-status documentation
check expecting `Compatibility only`. Additional focused cases were added after
that run; their final count is recorded below. No unrelated failure was repaired.


## Final checks and limits

All 72 primary benchmark records completed without a timeout. The 10,000-tip
comb half-tip case fell from 51.14 seconds to 0.152 seconds, with peak process
RSS falling from 1,574.8 MiB to 59.9 MiB. This is a workload-specific observation,
not a claim about every pruning call or overall ToyTree memory consumption.

Two 10,000-tip checked-update cases regressed by 15.7–19.9% in the fresh-process
measurements. Alternating warmed measurements put the net checked-versus-reference
overhead at roughly 6–8%; removing checks in the diagnostic-only variant makes
it faster than the reference. The new structural checks are intentionally kept.
The raw small-comb rooting result showed a 78.5% slowdown. This did not reproduce
in 12 alternating warmed batches of 20 operations: before 1.499 ms, after
1.286 ms (14.2% faster). Both raw and recheck records are retained.

Wide-polytomy half-tip pruning improved from 0.215 to 0.054 seconds at 1,000 tips
and from 26.03 to 5.94 seconds at 10,000 tips. The remaining superlinear cost
supports a future batch-reconnection project with explicit ordering tests; this
pass does not change the existing deletion/reconnection sequence.

The final focused suite passed all 129 cases. New validation/benchmark scripts
pass Ruff checks, changed files pass whitespace checks, and the documentation
build succeeds. Only changelog text changed in the published documentation;
no notebook outputs or figures required regeneration.
