# MultiTree ownership and atomic-edit validation

This pass hardens collection behavior without changing rooting, consensus, or
layout algorithms. It preserves the distinction between a direct constructor
sharing trees and the parser making independent member copies.

## Contracts

- `MultiTree(trees)` owns a new outer list and shares ToyTree members. Editing
  the caller's list no longer changes the collection. `.treelist` remains public
  and mutable; processing methods validate its members.
- Indexing, iteration, slices, and first-occurrence topology representatives
  expose stored tree references. `copy()` deeply copies data while retaining
  repeated-member aliases inside the copy. `toytree.mtree([tree, tree])` produces
  two independent copies.
- Rooting and unrooting prepare all distinct members, validate result metadata,
  refresh derived state, and prepare all commit dictionaries before changing
  originals. Success preserves ToyTree identities and replaces Node objects.
  A later-member or final-preparation failure preserves the collection and its
  inferred drawing-order cache. Successful edits invalidate that cache.
- Collection Node selectors must be owned by every distinct member. Names,
  regular expressions, and indices resolve on each original tree; indices do
  not imply biological correspondence.
- Tip alignment inspects tips only and uses finite nonnegative tolerances.
  Relative tolerance has no effect against zero. Label comparison includes
  multiplicity. Topology identity/grouping requires unique, nonempty names;
  differing valid tip sets are distinct topologies.
- Grid/cloud selection shares integer validation, retaining negative indices,
  repeats and order. All supplied indices are checked before grid truncation.
  Grids may be blank; cloud drawings require a nonempty selection.

## Evidence

The pre-change focused core, grid drawing, and rooting suite passed **90 tests**.
The expanded focused suite plus CLI lazy-import checks passed **201 tests**,
including **100 new cases** in `tests/core/test_multitree_hardening.py`.
The rooting and atomic-edit follow-up passed **699 tests**.
The final broader regression suite passed **2,889 tests** in 102 seconds. Its nine
warnings were the existing root-highlight and threshold-chain diagnostic warnings.

Tests inject failures on later members and on preparation of the last member's
commit state; inspect identities, parent/child links, cached heights, metadata,
and unchanged serialized input; verify independent and shared ownership;
compare collection edits with public single-tree calls; check retained pairwise
distances on small, multifurcating, zero-length, and unary trees; and exercise
sparse categorical/probability features through Newick/NEXUS round trips and
subsequent drawings. Existing rooting tests remain the scientific reference for
edge reassignment, root stems, and conflicting basal annotations.

The broader run initially exposed three existing refresh-count assertions:
atomic rooting refreshed already checked results a second time. Rooting and
unrooting now use their existing checked refreshes while retaining commit-state
preparation. Fault injection tests cover failures during both the actual refresh
and final commit-state preparation, without relying on a redundant second
refresh. All original nodes and metadata must remain unchanged in both cases.

Reproduce the focused suite:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/core/test_multitree_hardening.py \
  tests/core/test_multitree.py tests/drawing/test_draw_multitree.py -q
```

Reproduce the broader regression suite:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/core tests/io tests/drawing \
  tests/mod/test_mod_hardening.py tests/mod/test_mod_topo.py \
  tests/mod/test_prune_hardening.py tests/mod/test_collapse.py \
  tests/mod/test_root_unroot.py tests/mod/test_rooting_hardening.py \
  tests/mod/test_root_score_safety.py tests/mod/test_root_on_minimal_dlc.py \
  tests/mod/test_root_by_minimal_ancestor_deviation.py tests/mod/test_tree_move.py \
  tests/mod/test_rearrangement_audit.py tests/mod/test_subtree_stems.py \
  tests/infer/test_consensus.py tests/infer/test_consensus_metadata.py \
  tests/infer/test_consensus_hardening.py tests/cli/test_cli_lazy_imports.py -q
```

The canonical `docs/src/core-multitree.ipynb` was executed and regenerated,
including sharing/copy examples, predicate results, safe collection edits,
and unchanged inputs after an unmatched rooting query. Existing grid and cloud
figure choices were retained. The first execution attempt could not open local
Jupyter sockets in the sandbox; execution succeeded with local socket access.
The documentation build succeeded, and all 79 local links and assets in the
rendered tutorial resolved, including fragment targets. The tutorial was also
inspected in the browser at desktop and narrow widths.

## Limits

Atomicity concerns method validation, preparation, and ordinary edit failures;
it is not synchronization against concurrent external mutation or a guarantee
against process termination during commit. Direct edits to `.treelist` and
stored trees remain the caller's responsibility. Scientific annotations are
preserved according to the underlying rooting API, not re-estimated. File
publication changes and new collection analysis APIs are outside this pass.
