# Feature data and metadata

Values remain Node attributes; tree-level `_feature_metadata` stores their
interpretation and ownership. `feature_metadata` returns a deep defensive copy.
The setters validate all proposed values and metadata before committing an
in-place update. DataFrame imports validate the entire candidate tree, including
later columns, before changing the caller. Direct Node edits bypass validation.

`set_node_data` and `set_node_data_from_dataframe` own assignment and inheritance.
`get_node_data`/`get_tip_data` own tabular views and defensive pandas metadata.
Query expansion, relabeling, and visual mapping stay in their existing focused
modules. No new data container or general-purpose schema framework is introduced.

## Supported vocabulary

The private `metadata/schema.py:METADATA_TAGS` catalog records supported tags,
consumers, and acceptance tests. “Supported” identifies enforced behavior, not
scientific validation of arbitrary annotations.

| Tag | Contract and consumers | Evidence |
| --- | --- | --- |
| `association` | `node` or `edge`; controls repolarization during rooting and feature placement in text. Consensus and support producers register edges through the same registry. | `tests/core/test_metadata_ownership.py`, rooting and transfer-support tests |
| `state_labels` | Ordered unique strings or integers; setters validate values. PCM, categorical colors, and pie markers consume the order. | `tests/core/test_feature_metadata.py`, `tests/pcm/test_state_label_metadata.py`, CTMC/threshold metadata and drawing tests |
| `type` | `categorical` or `probabilities`; requires state labels. Probability rows must be finite, nonnegative, and sum to one. | Feature metadata, PCM, and schema round-trip tests |
| `notes` | String-keyed descriptions, provenance, units, or other annotations. No effect on calculations, units conversion, state interpretation, or edge ownership. | `test_notes_do_not_interpret_values` and transport tests |

Unknown top-level tags fail with a suggestion to use `notes`. Replacement metadata
changes interpretation/notes while retaining association unless explicitly set.
`metadata={}` therefore does not silently turn an edge feature into a node feature.
`metadata=None` first uses carried pandas metadata, then categorical dtype
declarations, otherwise retains the current entry. A categorical dtype supplies
both `state_labels` (including unused categories) and `type="categorical"`.
Order identifies states without selecting an ordinal model. Other dtypes do not
imply semantic tags. `tests/core/test_pandas_metadata.py` exercises these paths,
precedence, renaming, ownership, and persistence. `edge=True` sets edge association;
explicit contradictory ownership fails.

Value representation is described as `dtype`; interpretation is declared with
`metadata={"type": ...}`. Metadata inspection lists observed representations in
`dtype` (possibly mixed) and the interpretation in `type`. Parsing dtypes and
pandas output dtypes do not add a stored scientific metadata tag.

## Compatibility view

`edge_features` is a live `MutableSet` view of the registry. Assignment, add,
update, discard, clear, and in-place set operations change registry ownership
atomically. Nonmutating operations return ordinary sets. `dist` and `support`
are mandatory defaults, even after clearing or intersecting the view; only
custom memberships can be removed. Node names, heights, indices, and topology
properties cannot become edge features. The view is not an actual `set` instance.

Intrinsic defaults are supplied by the ownership layer and need no redundant
metadata entries. Custom associations are stored explicitly. Code that replaces
node graphs in place must copy the candidate's feature metadata too. Code that
copies trees must preserve metadata independently of values.

See [I/O architecture](../io/ARCHITECTURE.md) for persistence and migration.
Extending this vocabulary requires a real consumer, central validation, and
behavioral tests. Descriptive fields should remain notes until that work exists.
