# Ultrametric CLI and shared API safeguards — October 2026

This work hardens the command and public input boundaries. It does not change
model objectives, numerical fitting defaults, or the scoped scientific claims
in [the release ledger](release-status.json).

The pre-change focused baseline was 59 passing tests (CLI, dispatcher, shared
utilities, and fit-status contracts). Reproduced problems included overwritten
calibrations, silently coerced starts/workers, ignored fitting options in extend
mode, a single-tip fitting IndexError, and non-atomic tree output.

## Contracts tested

- All six CLI methods agree with their equivalent public Python calls; model
  calls also agree with the dispatcher. Existing reference and statistical
  tests remain intact.
- Shared fitting validation rejects fractional/Boolean counts, invalid bounds,
  invalid Boolean controls, and single-tip inference. Python and NumPy integer
  and Boolean scalars retain their documented roles. API default counts remain
  unchanged; only their literal representation and validation are tightened.
- Calibration selectors resolve once against the input tree, including explicit
  names/indices and regular expressions. Ambiguity and duplicate resolved nodes
  are rejected. Recorded calibrations include the default root age of 1.
- Tip extension checks actual path sums before mutation. It retains topology,
  order, internal edges, root stems, and data; invalid in-place requests leave
  the original untouched.
- CLI reports serialize public diagnostic fields without candidate trees.
  Nonfinite diagnostic values become JSON null. Completed unusable fits save
  requested diagnostics and return an error without publishing a tree.
- Tree/report serialization and staging finish before publication. Each file
  replacement is atomic; this is not a multi-file filesystem transaction.
  Report publication precedes tree publication and stdout emission. A later
  operating-system failure publishing the tree can leave a completed report.
- Metadata tests cover sparse attributes, ordered categorical/probability
  states, edge ownership, nested values, signed zero, root-only values, and
  repeated metadata-preserving Newick cycles.
- Discovery and help do not import scientific or plotting dependencies. Every
  help example runs, including rooting before dating, drawing, and plain export.

## Reproduction

Use the development environment with `OPENBLAS_NUM_THREADS=1`:

```bash
python -m pytest tests/mod tests/cli tests/io tests/data -q
python -m pytest tests/core/test_feature_metadata.py \
  tests/core/test_metadata_ownership.py tests/core/test_type_metadata.py \
  tests/core/test_pandas_metadata.py -q
python docs/cli_docs.py --examples
python docs/nb_to_md.py make-ultrametric mod-calibrations
python -m zensical build -f mkdocs.yml
python docs/cli_docs.py --check --links site
```

The full CLI suite also requires the configured HyPhy executable for its
independent external integration fixtures; those requirements are unchanged.
Both canonical dating notebooks were freshly executed and their pages
regenerated. CLI guide examples were executed from clean directories.

## Results

- Modification, CLI, I/O, and data suites: **2,690 passed**, one opt-in metadata
  performance test skipped, 13 existing threshold-mixing warnings.
- Latest targeted command/API and release-status checks: **227 passed**,
  including model-specific statistics added during final review.
- Focused help, documentation, metadata, and command/API checks: **352 passed**.
- Both dating notebooks executed successfully; all CLI guide examples ran.
- Documentation build succeeded; **384** workflow links, assets, incoming links,
  and CLI help destinations checked successfully. Focused lint and diff checks pass.
