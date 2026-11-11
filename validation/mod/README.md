# Tree modification validation

The [40-method audit](audit.md) links each public operation to its tutorial, interface, mutation behavior, distance semantics, and tests.

The [root-stem checks](root_stems.md) cover displayed stems and the optional
`include_stem` behavior of `prune` and `extract_subtree`.

## What was checked

- Topology edits: named tip sets, pairwise distances where promised, parent/child consistency, cached heights, donor independence, and failed in-place operations. Merge callbacks deliberately mutate their work tree and then raise, checking that the input survives unchanged.
- Branch lengths: scaling ratios, fixed tip/root heights under sliding, feasible height assignments, and dimensionless mean-one Gamma scaling. The distribution check uses a large seeded sample; it does not establish a biological rate model.
- Rearrangements: the three possible unrooted quartet splits supply an independent exact-distance oracle. Both alternatives occur once at distance one and none at distance two. Larger-tree iterator checks cover uniqueness and move behavior; these do not prove completeness for all tree sizes.
- Rooting: existing [rooting checks](../rooting/README.md) are retained and run with the modification suite.
- Dating: existing [release ledger and recorded reference studies](../penalized_pseudolikelihood/README.md) remain authoritative. Tutorials execute a common eight-tip example, inspect fit usability, and compare estimated with generating ages. One example is not a recovery study. No new external comparison is claimed.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/mod tests/infer/test_dlc_reconcile.py tests/cli/test_cli_root.py -q
python docs/nb_to_md.py mod mod-order mod-prune mod-collapse mod-resolve mod-add mod-rearrange mod-edges mod-perturb mod-topology make-ultrametric mod-calibrations mod-clock mod-discrete mod-uncorrelated mod-correlated
python -m zensical build -f mkdocs.yml
```

Support values and other inferred annotations are not re-estimated after an edit. Changed or newly created splits may invalidate their biological interpretation. Dating diagnostics are numerical checks, not confidence intervals. Large exact neighborhoods can be expensive; the tutorials use small trees deliberately.

## Recorded result (October 2026)

The combined command above passed **355 tests**. All **16** new or rewritten notebooks executed without errors. The documentation build completed; **529** local links across these pages and **199** across the retained rooting pages resolved, including fragment anchors. Earlier section anchors in `mod-topology`, `mod-edges`, and `make-ultrametric` were retained. Representative overview, grafting, rearrangement, and dating figures were inspected at desktop and narrow widths; tip labels in shared dating comparisons were enlarged after review.

The focused source lint checks passed. Existing long commented lines in `tree_move.py` and test-function docstring requirements were excluded from the targeted lint invocation; no algorithm checks were skipped for that reason.

## Rearrangement re-audit (9 October 2026)

Reviewed all six public NNI/SPR methods and their shared validators,
transactional in-place wrapper, neighborhood expansion, and move generators.
Existing hardening rejects unsupported shapes, duplicate tip names, invalid
lengths, move counts, modes, orders, and NNI edge indices. NNI retains the
exchanged internal edge length; SPR includes terminal subtrees and both cut
orientations and deduplicates the one-move neighborhood before sampling.

The expanded [rearrangement audit tests](../../tests/mod/test_rearrangement_audit.py)
independently construct all 15 five-tip unrooted binary topologies. Two such
topologies are NNI neighbors when exactly one of their two internal splits
changes. Breadth-first distances derived from this criterion agree with the
NNI iterator for every starting topology, including empty distance shells.
This oracle does not call the implementation's topology hashes or move generators.

Additional checks cover rooted/unrooted inputs, all-zero branches, seeds,
independent result objects, successful and failed in-place edits, invalid
lengths and selectors, unsupported shapes, duplicate names, zero moves, and
empty exact-distance samples. The existing independent quartet oracle covers
both NNI and SPR. Larger SPR tests check uniqueness, seed behavior, root-position
invariance, and structural validity; they do not independently establish full
SPR neighborhood completeness for arbitrary tree sizes. Metadata on changed
splits is not re-estimated, and these tests are not an external algorithm benchmark.

The following command passed **116 tests**. No additional production-code fix
was required by this re-audit.

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/mod/test_rearrangement_audit.py tests/mod/test_tree_move.py tests/mod/test_mod_hardening.py -q
```

### Naming an NNI replacement

`move_nni(..., name="NNI")` optionally names the single replacement internal
node. The default remains unnamed and the existing positional arguments retain
their meanings. Five additional checks cover rooted and unrooted inputs,
copy/in-place behavior, reset support, unchanged lengths and topology, and
legacy positional calls. The focused command above now passes **121 tests**.

### Selecting an NNI edge by node query

`move_nni` now accepts a node name or Node object in `edge`, or a list/tuple
of queries whose MRCA selects the incoming edge. Queries resolve on the input
tree and the resulting tip split is matched after unrooting. This also handles
the two sides of a binary root without relying on unstable indices. Bare integer
inputs retain their existing post-unrooting index semantics.

The focused suite passes **157 tests**, including equivalence among name,
MRCA, regular-expression, Node-object, and grouped-index queries; both sides
of the root split; copy/in-place behavior; and failures for empty, missing,
root, terminal, malformed, and foreign-node selections. The shared atomic-edit
wrapper now remaps Node objects in `edge` to its working copy.
