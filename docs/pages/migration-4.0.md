---
section: Getting Started
---

# Migrating from 3.0.11 to 4.0

4.0 is in development. This guide compares the published **3.0.11** API with
the 4.0 development code. It does not announce a release. Use the documentation
matching your installed version, and retain the version and commit with analyses
whose results must be reproduced.

Python 3.10 or newer is required. Optional acceleration, Bayesian methods,
documentation tools and figure export have separate installation extras.
RAxML-NG remains a separately installed executable.

## Renamed and replaced interfaces

The replacements below are supported public entry points. Renaming a function
does not guarantee identical arguments, returned data, or random draws.

| 3.0.11 interface | 4.0 replacement or action |
| --- | --- |
| `toytree.rtree.rtree` | `toytree.rtree.random_topology`; choose `model="yule"` or `"pda"`. Label randomization defaults to True. Use `randomize_labels=False` for traversal-order labels. |
| `toytree.rtree.coaltree` | `toytree.rtree.coalescent_tree`; review population size, sampling and time units. |
| `toytree.rtree.bdtree` | Choose `birth_death_conditioned_tree` for a conditioned tree or `birth_death_process` for a forward process and its report. This is not a one-to-one argument translation. |
| `random_names` in shape generators | `randomize_labels`; `names` supplies explicit labels. Use keywords: positional argument positions have changed. |
| `toytree.infer.neighbor_joining_tree` | `toytree.infer.matrix_to_nj` |
| `toytree.infer.upgma_tree` | `toytree.infer.matrix_to_upgma` |
| `toytree.infer.get_consensus_tree` | `toytree.infer.consensus_tree` |
| `toytree.infer.get_consensus_features` | `toytree.infer.consensus_features`; explicitly request `features` and/or `edge_features` for summaries. |
| `toytree.network.parse_network_to_tree_and_admix` | `toytree.network.parse_network`; inspect the returned `AdmixtureEvent` objects. |
| `simulate_continuous_bm` | `simulate_continuous_trait(model="bm", params=sigma2, root_state=...)`; one trait returns a Series. Use separate calls or the multivariate simulator for multiple traits. |
| `simulate_discrete_data` | `simulate_discrete_trait`; review the model and root distribution arguments. |
| `feature=` in independent contrasts and PIC reconstruction | `trait=` |
| `state_frequencies=` in `get_markov_model` | Review `root_prior=`. A root prior controls the ancestral-state distribution; it is not interchangeable with the stationary frequencies of Q. |
| `toytree.enum.get_num_labeled_trees` | `get_num_labeled_histories` for ranked histories; `get_num_bifurcating_trees` for unranked topologies. |
| `get_num_quartets(..., method=...)` | Omit `method`; the supported calculation returns the exact combinatorial count. |

The `MultiTree.get_consensus_tree` and `MultiTree.get_consensus_features` methods
remain available. `conditional` now defaults to False in the feature-mapping
wrapper. Supply it explicitly when conditional terminal-edge summaries are
required. Consensus branch lengths are split-matched means, with separate
summary fields; they are not a joint branch-length fit. See [Consensus trees](infer-consensus.md).

## Drawing and annotations

`toytree.style` has been removed. Import `TreeStyle`, `SubStyle`, and
`get_base_tree_style_by_name` from `toytree.core`; import color and numeric-range
mapping helpers from `toytree.color`. Private style validators and CSS conversion
helpers have no supported replacement. Pass validated options to drawing and
annotation methods instead.

Trees no longer carry a persistent `tree.style`, and
`MultiTree.reset_tree_styles` has been removed. Pass drawing options explicitly
to each `draw()` call. Root stems are shown by default when present; use
`root_stem=False` to hide them.

| 3.0.11 interface | 4.0 action |
| --- | --- |
| `add_tip_labels` | Use `add_tip_text`; review positioning and style options. |
| `add_node_pie_charts`, `add_edge_pie_charts` | Use `add_node_pie_markers`, `add_edge_pie_markers`. |
| `add_axes_scale_bar` | Use `add_axes_scale_bar_to_tree` for a tree or `add_axes_scale_bar_to_mark` for an existing mark. |
| `draw(node_as_edge_data=...)` | Use explicit edge labels and the edge annotation methods. |
| `draw(edge_markers=...)` | Draw the tree, then call `tree.annotate.add_edge_markers(axes, ...)`. |
| `draw(shrink=...)` | Review canvas dimensions, axes bounds, padding and label extents; there is no equivalent public keyword. |
| `add_axes_box_outline(margin=..., padding=..., **kwargs)` | Review `region`, `expand`, `style`, and `behind`. |
| `get_node_mask(unmask=...)` | Pass node queries positionally to `get_node_mask(*show, ...)`; True selects visible nodes. |
| `toytree.layout.get_tip_labels_angles` | Use the supported layout objects or `draw(tip_labels_angles=...)`; no standalone replacement is exported. |

See [Drawing options](drawing-options.md), [Annotations](anno-add-edge-markers.md)
and [Coordinates and axes](drawing-coordinates.md). Prefer keyword arguments
when drawing: several optional arguments were inserted or removed.

## Changed results and defaults

- `get_treedist_rfg_ms` and `get_treedist_rfg_msi` now default to
  `normalize=False`. Set `normalize=True` explicitly when the normalized metric
  is intended; scientific corrections can still change earlier results.
- `prune` and `extract_subtree` omit the incoming root stem by default. Set
  `include_stem=True` to retain it.
- Structural edits may replace Node objects. Re-select nodes after editing a
  tree, rather than retaining node references or assuming indices are stable.
- Random generators and branch-rate simulation have corrected distributions
  and validation. A seed is reproducible within the documented implementation;
  it is not a promise of identical draws across 3.0.11 and 4.0.
- Equal-splits/DR, RED, and ensemble percentile calculations include scientific
  corrections. Do not assert equality to old numerical output where the old
  calculation was wrong. Refer to the method's validation record.
- Network major-parent selection follows inheritance probabilities. This can
  change the selected backbone, event metadata, auxiliary tips and indices.
- Text writers now use `"auto"` formatters. For explicit numeric precision,
  supply a format such as `dist_formatter="%.12g"`. Compare parsed values and
  metadata rather than assuming byte-identical Newick output.
- `set_log_level()` defaults to no explicit level; request `"INFO"` when that
  is the intended setting.

## Data and persistence

Metadata owns node/edge association and validated interpretation. `edge_features`
remains a synchronized view. Descriptive provenance and units belong in `notes`;
they do not change calculations or convert units. Unknown interpretation keys
are rejected. See [Feature data](core-data.md) and [pandas integration](data-pandas.md).

Use `include_metadata=True` with supported text writers to retain schemas and
state order. Plain Newick cannot retain all feature interpretation. Native
transport has explicit compatibility paths; arbitrary pickles of private
classes or optimizer state are not a cross-version interchange contract.
Checkpoint continuation is supported only for the documented source/environment
combinations. Retain old environments when exact continuation is required.

The CLI has a new command structure. Consult `toytree --help` and the
[CLI guide](command-line.md) when migrating shell scripts. Its pipelines use
metadata-preserving text. Binary CLI transport was a development feature and
is not part of the 4.0 public interface.

## New inference workflows

`infer_distance_tree`, `infer_likelihood_tree`, their standalone bootstraps,
`Alignment`, automatic model estimation and JSON reports were added after
3.0.11. Their development-era argument changes are not removals from that release.
The same distinction applies to the removed development-only
`infer.consistency_and_retention_indices` alias; use the PCM method.

High-level ML methods estimate supported model parameters unless fixed explicitly.
Low-level scoring/fitting remains explicit. Sequence simulation uses a model
object specifying parameters and returns an Alignment by default.
See [Distance trees](infer-distance-trees.md), [Likelihood trees](infer-likelihood-trees.md)
and [Alignments](infer-alignments.md).

## Audit scope

The development record in `validation/release_4_0` contains the complete static
name/signature comparison and the reviewed removal inventory. This guide covers
the important semantic differences. Static comparison cannot detect every
behavioral change, certify numerical equivalence or validate third-party code.
Migration tests and the existing scientific regression suites provide additional
checks; release readiness is recorded separately from this audit.
