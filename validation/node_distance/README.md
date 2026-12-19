# Node-distance hardening

This pass covers the ten public path, scalar-distance, matrix, descendant, and
farthest-node methods, through both module and bound-tree entrypoints. No CLI
commands or scientific distance definitions were added. The focused pre-change
baseline passed 68 tests (`test_nodedist.py` and `test_distance_audit.py`).

## Contracts

- Endpoints must resolve to one owned Node. Python/NumPy integer indices,
  negative indices, names, and regex selectors retain their meaning; Booleans
  cannot masquerade as indices. Numeric strings are names, not indices.
- Switches accept Python/NumPy Booleans, rejecting truthiness coercion. Both
  farthest methods default to the root when `node` is omitted or None.
- Weighted lengths must be finite and nonnegative only on edges contributing
  to the requested calculation. Root stems are excluded. Self-distance is zero;
  topology-only and path-only methods do not inspect branch lengths.
- Weighted output is floating point; topology-only output counts edges as
  integers. Scalar path sums use `math.fsum`; traversal and matrix additions
  check finite results without leaking numerical warnings. Unrepresentable
  sums raise ToytreeError with rescaling guidance. Matrices and traversals use
  ordinary floating-point additions, so agreement with exact references is
  within rounding tolerance, not a bitwise exact-sum guarantee.
- DataFrame defaults retain tip names and string internal indices, even if
  labels collide. `labels="idx"` with `df=True` selects unique integer node
  labels. This is available on all three matrix methods; rows/columns retain
  current node-index order. Other label modes and labels without df=True fail.
- Descendant iteration resolves, validates, and prepares the requested subtree
  at first consumption before yielding any results. The starting node is first,
  at zero, followed by preorder descendants. Distances are a prepared snapshot;
  Node objects retain their identity. Preparation takes linear time and storage.
- Farthest search is linear, includes internal nodes, and selects the lowest
  current index on equal computed distances. No distance matrix is allocated.
- No call edits topology, indices, names, lengths, heights, values, or metadata.

## Matrix implementation and scope

A postorder traversal holds selected descendants and distances to each current
ancestor, fills cross-child pairs once, and discards consumed child frontiers.
The output has only k-by-k entries for k requested nodes, with O(n + k**2)
storage and O(n*k + k**2) work. There is no full all-node intermediate for tip or
internal blocks, and no cancellation-prone subtraction of root depths.

Traversal stops at the common ancestor of all selected nodes. An internal-only
matrix ignores terminal lengths; tip-only matrices ignore unary trunks above the
tips' common ancestor. A singleton or empty block has no connecting edges to
validate. With valid lengths, subset outputs agree with full-matrix blocks.
Invalid lengths outside a subset's paths can prevent the full matrix from being
computed without preventing that subset from being returned.

## Tests and references

The added test file contains 172 cases. Together with the existing graph audit,
these cover all entrypoints, graph edge counts, endpoint ordering, duplicate and
numeric names, foreign Nodes, ambiguous regex, NumPy controls, single-tip trees,
polytomies, unary nodes, root stems, zero ties, empty matrices, relevant-edge
validation, failure before yielding, input preservation, and metadata Newick
round trips. Allocation/search guards verify that subset/farthest methods do
not fall back to an all-node matrix.

Independent undirected-graph references sum complete paths with Fraction, then
round once for comparison. Cases include adjacent floats, subnormal lengths,
large finite magnitudes, mixed scales, and a seeded exponent corpus. Scalars
agree exactly with the rounded reference; matrices/traversals agree within
explicit floating-point tolerances. Overflow tests promote RuntimeWarnings to
errors and require actionable ToytreeError instead.

Reproduce the affected integration suite:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest \
  tests/distance tests/mod/test_root*.py tests/pcm/test_phylosignal*.py \
  tests/pcm/test_pgls.py tests/pcm/test_pgls_pruning.py \
  tests/pcm/test_pgls_uncertainty.py tests/pcm/test_cleanup_diversification.py \
  tests/pcm/test_vcv.py tests/io tests/core/test_feature_metadata.py \
  tests/core/test_metadata_ownership.py tests/core/test_type_metadata.py \
  tests/cli/test_distance*.py tests/cli/test_cli_lazy_imports.py -q
python validation/distance/check_reference.py
```

The saved ape 5.8.1 reference comparison passes for the tip matrix, RF, and
branch score with equal terminal lengths. This reused the existing saved R
reference; it did not rerun R or establish a cross-package performance claim.

## Reproducible allocation and timing measurements

`benchmark.py` measures 256-tip balanced, ladder, and star trees, plus a two-tip
tree under 256 unary ancestors. Each case warms up, then records the minimum of
five runs without allocation tracing; peak Python/NumPy traced allocation is measured in
a separate run. Input-tree construction and imports are outside the timings.
Run from the repository root using the same interpreter and dependencies:

```bash
OPENBLAS_NUM_THREADS=1 python validation/node_distance/benchmark.py --output results.json
```

`before.json` was recorded before replacing the matrix implementation;
`after.json` records this implementation on the same machine. These are small,
shape-dependent measurements, not universal speed guarantees. Memory is traced
peak allocation rather than process RSS. An all-node unary-chain calculation
has additional checking overhead; its timing regression is retained below.

| Shape | Block | Before ms | After ms | Before MB | After MB |
|---|---|---:|---:|---:|---:|
| balanced | node | 37.177 | 19.311 | 6.373 | 2.806 |
| balanced | tip | 33.975 | 13.475 | 6.373 | 0.854 |
| balanced | internal_node | 34.022 | 12.515 | 6.373 | 0.817 |
| ladder | node | 353.868 | 19.784 | 6.898 | 2.165 |
| ladder | tip | 324.227 | 15.262 | 6.898 | 0.565 |
| ladder | internal_node | 334.354 | 12.072 | 6.898 | 0.558 |
| star | node | 245.727 | 9.715 | 1.622 | 0.651 |
| star | tip | 227.703 | 9.219 | 1.622 | 0.647 |
| star | internal_node | 229.174 | 0.004 | 1.622 | 0.001 |
| unary | node | 7.650 | 10.222 | 1.915 | 0.575 |
| unary | tip | 7.628 | 0.103 | 1.915 | 0.009 |
| unary | internal_node | 7.527 | 10.334 | 1.915 | 0.566 |

## Final validation and documentation

On 2026-10-21, the full affected command above passed **1,123 tests**, including
all **172 new cases**, with ten existing scientific/deprecation warnings.
The saved independent reference comparison and scoped Ruff checks also passed.

The three canonical tutorials (`distance-node`, `distance-matrices`, and
`distance-descendants`) were executed with fresh kernels, saved, and published.
The documentation build succeeded. Browser review confirmed the annotation
path highlight and the name/index matrix tables. All 119 article links, page
assets, and fragment targets checked on these three pages resolved; links to
new GitHub validation records were checked against the local repository files.
The wider navigation check exposed an unrelated existing sidebar link to the
missing `drawing-toytree-toyplot.md` page. That navigation entry was not changed
as part of node-distance hardening. This review did not change site styling or
establish a new mobile layout audit.

Reproduce notebook publication and the build:

```bash
python -m nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=180 docs/src/distance-node.ipynb \
  docs/src/distance-matrices.ipynb docs/src/distance-descendants.ipynb
python docs/nb_to_md.py --no-execute \
  distance-node distance-matrices distance-descendants
python -m zensical build -f mkdocs.yml
```

Sidebar follow-up (2026-10-22): the broken `toytree + toyplot` entry now links
to the existing Drawing coordinates guide, including its multiple-Cartesian
Toyplot examples. The documentation rebuild passed, and the rendered sidebar
link was verified on both a distance page and the destination page.
