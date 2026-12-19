# Consensus inference validation

Scientific checks established on 2026-10-09; CLI/API metadata and target-mapping
coverage extended on 2026-10-20. The revision fixes small-tree tip loss, incomplete unary
length aggregation, inconsistent basal-length mapping, invalid threshold acceptance,
and stale or incorrectly sampled feature summaries. The statistical selection and branch-length rules are unchanged by the CLI/API
update; both mapping entrypoints now default to conditional=False. The canonical executed tutorial is
[`docs/src/infer-consensus.ipynb`](../../docs/src/infer-consensus.ipynb).

## Evidence

| Component | Checks and evidence | Limits |
|---|---|---|
| `consensus_tree` | Independent edge-deletion traversal reconstructs splits and lengths. Hand-counted frequencies verify support and cutoffs; input permutations, rotations, and rerooting exercise invariance. One-, two-, and three-tip trees, stars, unary chains, collapsed trees, and invalid input are covered. | The inclusive cutoff and equal-frequency conflict-collapse rule are preserved, not replaced by another package's conventions. The default admits compatible minority splits. |
| Length summaries | Basal lengths 3 + 5 must map as 8; unary lengths 2 + 3 must become 5. Both inference and mapping use the same split collector. Root stems are excluded. Two-tip results preserve the single path and use equal basal halves. | Root location cannot be inferred from the single two-tip edge. Split means condition on occurrence; absent splits do not contribute zeros. |
| `consensus_features` | Known numeric observations verify mean, median, population standard deviation, extrema, range and count. Missing/nonnumeric values, repeated mapping, absent splits, stale fields, conflicting equivalent-edge annotations, and copy independence are checked. Large finite feature values exercise scaled summary calculations. | Only length is additive. Ambiguous finite non-additive metadata on equivalent basal/unary edges now raises an error. No ancestral state or time inference is performed. |
| Conditional terminal mapping | Distinct tip lengths are retained instead of neighboring internal values. Matching attachment versus changed attachment alters counts as expected; rerooting does not alter attachment signatures. | A terminal edge is sampled only if its full local incident tip partition matches the target; a less-resolved target can have zero matching observations. This intentionally changes the previous incorrect behavior. |
| Rooted mapping | Rooted ultrametric sources supply height summaries automatically, including root heights; clade support/counts and geometry are checked. Non-ultrametric and unrooted sources are rejected. | Rootedness uses ToyTree's existing representation (a bifurcating root). Heights are annotations, not replacement ages. Unary nodes with incompatible feature observations are ambiguous rather than arbitrarily selected. |
| MultiTree / CLI | Wrapper defaults match the module; support-only mapping, target mapping, piped input, NEXUS translation, portable metadata, atomic publication, and lazy discovery are tested. | Rooted height mapping requires a rooted target and rooted ultrametric sources. The CLI rejects no-op conditional options. |
| Metadata | Categorical/probability inputs and inconsistent ownership fail; custom edge features route automatically. Summary ownership and provenance survive Newick cycles; stale generated metadata is replaced. | Only compatible source notes are retained. Summary output names are reserved; requested-input collisions are rejected. |
| External reference | [`compare_ape.R`](compare_ape.R) records ape 5.8.1 strict and 0.5-cutoff unrooted consensus outputs in [`ape-reference.tsv`](ape-reference.tsv). [`check_reference.py`](check_reference.py) independently enumerates splits and checks topology and support to absolute tolerance 1e-12. Both cases pass. | The fixture has frequencies 1, 2/3 and 1/3, avoiding the 50% boundary. No external agreement is claimed for lengths, feature mapping, conditional sampling, or all tie rules. |

The new regression suite is
[`tests/infer/test_consensus_hardening.py`](../../tests/infer/test_consensus_hardening.py).
Existing tests in `tests/infer/test_consensus.py` and
`tests/cli/test_consensus_cli.py` are retained.

## Reproduction

Run from the repository root in the development environment:

```sh
OPENBLAS_NUM_THREADS=1 python -m pytest \
  tests/infer/test_consensus*.py tests/cli/test_consensus*.py tests/core/test_multitree.py \
  tests/mod/test_rooting_hardening.py tests/mod/test_root_unroot.py tests/distance -q
Rscript validation/consensus/compare_ape.R > validation/consensus/ape-reference.tsv
OPENBLAS_NUM_THREADS=1 python validation/consensus/check_reference.py
python docs/nb_to_md.py infer-consensus
python -m zensical build -f mkdocs.yml
```

The original 2026-10-09 consensus and CLI validation passed **54 tests**. The focused regression run passed **246 tests**, with one pre-existing disabled
alien-tree test and two parsimony deprecation warnings. A broader run including
all `tests/core` passed 372 tests and failed one existing node-height test (before
the last two consensus regression cases were added). That failure reproduces in
isolation: `TestToyTreeNodeMethods.test_node_height` attempts to raise tip `b`
above its parent, which the current modification validation rejects. Neither
that test nor the node-height implementation was changed here.

The 2026-10-20 extension passed **120 focused consensus and CLI documentation
tests**, including execution of all six help pipelines and the workflow guides.
The broader core/modification/data/I/O/CLI run passed **2,972 tests** with one
opt-in transport performance test skipped and 14 scientific/deprecation warnings.
HyPhy fixtures were run with the installed executable. Both saved ape reference
comparisons still agree on topology and split support. The documentation build
and 351-link CLI guide check passed.

The tutorial was executed and its outputs saved. Internal links and retained
legacy anchors are checked against the built page; representative input,
threshold, and annotation figures are inspected at desktop and narrow widths.

## Behavioral compatibility

- Finite numeric thresholds in [0,1] are required; NaN and Boolean thresholds
  are no longer silently accepted. Nonroot lengths must be finite and nonnegative.
- Requested missing summary fields become NaN with count zero, and internal
  support is refreshed even on an arbitrary target tree. Unrelated annotations
  remain intact.
- Conditional mode samples the tip's own incoming edge with a matching attachment,
  rather than assigning an internal edge's value to nearby tips.
- Numeric feature samples omit missing, nonfinite, Boolean, complex and textual
  values. Conflicting finite values on equivalent edges fail explicitly; summary
  ranges or combined lengths outside floating-point range also fail explicitly.
- Source trees and supplied targets are never edited in place. Unrooted mapping
  still removes the target's arbitrary root when possible, including its root-only
  attributes and otherwise orphaned metadata; it preserves the
  unrooted geometry rather than treating a changed root as a new observation.

- Both feature-mapping API entrypoints now default to conditional=False and
  allow support-only mapping. CLI --ultrametric requires a rooted --target;
  --min-freq cannot be combined with --target.
- Numeric summaries reject categorical/probability interpretation and conflicting
  ownership. Generated names are reserved output slots; requested source-feature
  collisions fail, while intentionally recomputed summaries refresh their metadata.

## References

[PHYLIP Consense](https://phylipweb.github.io/phylip/doc/consense.html) describes
strict, majority and extended-majority rules. [ape consensus](https://search.r-project.org/CRAN/refmans/ape/html/consensus.html)
documents the rooted/unrooted reference configuration. These references support
the definitions; the saved scripts and outputs delimit the comparisons actually run.
