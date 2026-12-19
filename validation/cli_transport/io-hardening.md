# CLI export hardening — October 2026

The audit baseline passed 424 targeted CLI tests, but an injected interruption
in the old `Path.write_text` publication path replaced an existing destination
with a partial Newick string. The CLI shared writer now serializes completely
and delegates publication to the existing atomic publisher. This protects `io`,
`root`, and `rtree` without changing their inference or export policies.

## Contracts

- `None` and `-` select stdout; strings and Paths select files. Output retains
  UTF-8 encoding and its final newline. Existing file permissions are retained.
- Serialization, temporary-write, and replacement failures do not modify an
  existing destination. Temporary files are cleaned up. Same-path input/output
  is safe because input loading precedes publication.
- `io` checks negative indices, format strings, incompatible flags, syntax-token
  combinations, and obvious output path errors before reading a tree.
- Index bounds, feature availability, metadata, and omitted-length ownership
  checks remain tree-dependent. The writer's existing optimized validation and
  custom-syntax parser audit remain intact; no extra parse pass was added.
- Prefixes may be empty; empty input unpack disables list inference. Delimiters
  and assignments must be nonempty and different; output packing must also be
  nonempty and differ from both. Standard NHX and supported multicharacter
  syntax round-trip with matching parser settings.
- Default output preserves ToyTree metadata. `-m` exports extended NHX; `-x`
  exports plain Newick with selected internal labels and lengths. Existing
  aliases, omissions, tagging behavior, and Python writer defaults are retained.
- Lightweight `io --schema` reports modes, defaults, format inference, and
  restrictions without importing NumPy, SciPy, pandas, or Toyplot.

## Regression coverage

`tests/cli/test_io_hardening.py` compares exports with public writer calls;
checks typed values by ordered structural position; verifies repeated metadata
Newick/NEXUS cycles; and injects partial temporary writes and failed replacements
through all three shared callers. It also executes every help example and checks
stdin, mocked URLs, output suffixes, exact filenames, permissions, schema discovery,
custom syntax, and early validation. Existing export, metadata, rooting, and
simulation assertions remain intact. The help fixture now expects the seven
planned examples, including explicit collection selection.

Python writer file-publication semantics were not changed. Atomic replacement
is not a promise of crash durability across sudden power loss, nor a multi-file
transaction. Stdout is fully serialized before emission but cannot be rolled
back if a downstream process exits while receiving it.

## Reproduction

Run in the development environment with `OPENBLAS_NUM_THREADS=1`:

```bash
python -m pytest tests/cli tests/io tests/rtree tests/mod/test_root*.py \
  tests/core/test_feature_metadata.py tests/core/test_metadata_ownership.py \
  tests/core/test_type_metadata.py -q
python docs/cli_docs.py --examples
python docs/nb_to_md.py write_trees
python -m zensical build -f mkdocs.yml
python docs/cli_docs.py --check --links site
```

The full CLI suite uses the configured HyPhy executable for its existing
external integration tests. The writing notebook's obsolete binary-transport
and ordinary-`io` guidance was corrected; current metadata and HyPhy missing-tag
behavior is documented. The notebook was freshly executed before publication.

## Results

- The focused export, transport, help, prefix, and lazy-import run passed all
  **228 tests**.
- The broader CLI, I/O, simulation, rooting, and metadata run passed **2,171
  tests**, with one optional performance test skipped. Its six failures were in
  new fixtures that incorrectly requested the derived `height` attribute as
  stored data. The fixtures now explicitly exclude derived `idx` and `height`,
  matching the transport contract; all six passed in the focused rerun. No
  scientific or round-trip assertions were removed.
- Every CLI guide example and every `io` help example executed successfully.
  The canonical writing notebook executed and its page was regenerated.
  All **12 documentation integration tests** passed after publication.
- The documentation build succeeded. Publication checks found no stale pages;
  all **392** checked guide links, assets, incoming links, and help links resolved.
- Focused Ruff checks and whitespace checks passed.
