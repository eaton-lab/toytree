# Tree I/O and feature metadata

`toytree.tree`, `toytree.mtree`, `toytree.io` and tree methods remain the public
entrypoints. Implementation imports are private and have no forwarding shims.

## Ownership

- `io/src/trees/parse.py`: input sources, record selection, and NEXUS translation.
- `io/src/trees/_text.py`: small quote/comment-aware scanners shared with network
  parsing. It does not import tree/data implementations.
- `io/src/trees/newick.py`: iterative node construction and per-node feature
  values. A comment before a branch length describes a node; one after it
  describes an edge. Internal labels retain their existing interpretation rules
  for ordinary text; opt-in schema output records their feature name.
- `io/src/trees/nexus.py`: trees blocks, translation tables, and tree records.
- `io/src/trees/writer.py`: formatting and writing, including quoted labels.
- `io/src/trees/_schema.py`: versioned JSON schema envelopes in text. This layer
  invokes the data validators; it does not define a second metadata vocabulary.
- `io/src/transport/binary.py`: native transport for Python callers only. CLI streams use
  metadata-preserving Newick. Pickle is for trusted local exchange, not untrusted inputs.
- `io/src/alignment.py`: alignment parsing remains independent of tree metadata.
- `data/_src/metadata`: feature ownership, tag validation, pandas transfer, and
  migration. Its exports are lazy so plain tree parsing avoids pandas/NumPy.

There is no mutable module-level parser state or tree cache. Configuration and
buffers belong to one call. Schema reads are defensive copies; no wrapper keeps
a second independently mutable edge registry.

## Text schema

`write(include_metadata=True)` emits a final root comment
`[&&TOYTREE:metadata_v2=<URL-safe-base64 JSON>]`. It contains scientific
feature metadata, an internal-label hint, and a declaration that typed values
are present. Readers accept version 1 records too, including the early form
without an internal-label hint. Unknown versions and malformed envelopes fail.

`_values.py` implements the restricted value vocabulary independently of the
scientific feature metadata. Finite float values remain readable decimal
metadata. Other supported values use `TT2_` followed by hex-encoded tagged JSON
in their node/edge comment position. The version declaration activates decoding;
ordinary Newick treats that prefix literally. Container tags preserve tuple/list
identity, mapping order, nulls, and nonfinite floats. NumPy values normalize to
Python values; pandas missing sentinels normalize to null. Notes retain their
existing strict JSON contract. No object imports or evaluation are performed.

Names are retained independently of internal labels. Root features are written
with an explicit zero stem when needed to retain edge ownership. The parser
preserves explicit root lengths and uses zero only for omitted root lengths.
Numeric defaults use shortest round-trip formatting; explicit format strings
may intentionally round values. Only emitted features receive scientific schema
entries, and invalid data is rejected before opening the destination.

### Validation and serialization performance

The topology scanner retains protected label/comment tokens for payload
extraction. Balanced-block scanners visit structural delimiters rather than
each character of long encoded values. Curly trait labels and the historical
two-comment syntax without a distance retain the general payload parser.

Metadata writes track emitted features while encoding, using state local to
one write. With automatic formatters, standard comment syntax, simple feature
names and ordinary name/support internal labels, the writer validates the
source schema and values directly instead of parsing its output into a second
tree. Values changed by normalization are checked against their encoded
interpretation too. Exact builtin scalars and containers with automatic
formatting preserve their interpretation and reuse the source value check;
NumPy values and subclasses never assume that equivalence. For example, masked
probability arrays can introduce null entries and must still fail validation.

Explicit formatters, omissions, custom comment syntax, custom internal labels,
and unusual feature names retain the complete parser audit. Both original and
rounded values must satisfy the schema: formatting cannot repair an invalid
source or produce invalid probability vectors. Public readers always validate
their inputs. No validation result is cached on a mutable tree, and the v2 wire
format is unchanged.

`validation/metadata_serialization/benchmark.py` records per-stage timings,
all repetitions, output sizes and SHA-256 digests. Run from the repository with
`PYTHONPATH=. python validation/metadata_serialization/benchmark.py --stage local
--pipeline --output /tmp/metadata-timings.json`. It measures 1,000- and 10,000-tip
plain/annotated trees and an optional three-command rooting pipeline, after one
warmup and with three timed repetitions. Baseline, parser, writer and final
reports are retained alongside the script. The regression suite includes
pre-optimization output digests, generated parser comparisons, normalization,
rounding, mutation and destination-preservation checks.

## Native transport and migration

V3 writes the node graph and unified feature metadata, including custom edge
associations. V1 node-only and V2 metadata payloads remain readable. Old native
payloads did not save custom edge ownership, so it cannot be reconstructed.
Legacy full-tree pickle state does carry the old `edge_features` set and migrates
it into the registry. Conflicting ownership is rejected rather than guessed.
Legacy descriptive tags move under `notes`; conflicting note keys are rejected.
Existing tree copies, rooting, pruning, and topology commits preserve the schema.

To add a format, keep syntax and transport concerns in I/O and use the existing
metadata validators. To add a behavioral tag, document its consumer and tests in
`METADATA_TAGS`, validate it centrally, and add round-trip tests. Parser-specific
notes must not acquire scientific meaning merely because they are present.
