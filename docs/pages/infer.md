<div class="nb-md-page-hook" aria-hidden="true"></div>

# Phylogenetic inference

ToyTree provides complete workflows for inferring a tree from aligned DNA, methods for combining existing trees, and individual routines for exploring how inference works. Start with a workflow unless you need control over a particular step.

## Infer a tree from an alignment

The main workflows connect data preparation, tree inference, and optional bootstrap support. Begin with `infer_distance_tree` for a straightforward distance-based analysis. Choose `infer_likelihood_tree` when you want to search tree relationships under an explicit evolutionary model.

| Workflow | What it does | Learn more |
| --- | --- | --- |
| `infer_distance_tree` | Estimates sequence distances and builds an NJ or BIONJ tree, with optional branch-length refinement and bootstrap support. | [Distance trees](infer-distance-trees.md) |
| `infer_likelihood_tree` | Starts from a distance tree and searches alternative relationships using likelihood, with optional bootstrap support. | [Likelihood workflow](infer-likelihood-trees.md) |
| `infer_parsimony_tree` | **Planned—not yet available.** A workflow for seeking trees that explain the alignment with the fewest character changes. | [Parsimony trees](infer-parsimony-trees.md) |

Distance inference estimates unrooted relationships. Likelihood search also requires additional information to place a biological root, and a bounded search does not guarantee the global optimum. Bootstrap support describes stability under site resampling, rather than certainty that a relationship is correct.

To prepare your input, see [Read and manage alignments](infer-alignments.md); to generate a controlled example, see [Substitution models and simulation](infer-sequence-models.md).

## Summarize or combine existing trees

These methods start from trees rather than an alignment.

| Method | What it does | Learn more |
| --- | --- | --- |
| `consensus_tree` | Summarizes recurring relationships in trees with the same taxa, such as bootstrap replicates. | [Consensus trees](infer-consensus.md) |
| `mrp_supertree` | Combines relationships from source trees with overlapping taxon sets. | [Supertrees with MRP](infer-mrp.md) |

A consensus can leave conflicting relationships unresolved. A supertree addresses how partially overlapping sources fit together; it is a different task from inferring a tree directly from sequences.

## Explore the component methods

The individual routines are primarily useful for developers, teaching, and customized analyses. Many perform steps built into the main workflows, allowing you to inspect intermediate results or replace one step. Their tutorials explain the assumptions, options, and limitations.

- **Sequence distances:** calculate [mismatch and corrected distances](infer-sequence-distances.md) or [likelihood-based distances](infer-sequence-likelihood.md) from an alignment.
- **Matrix-to-tree methods:** use [`matrix_to_nj`](infer-neighbor-joining.md) or [`matrix_to_bionj`](infer-bionj.md) for unrooted relationships, or [`matrix_to_upgma`](infer-upgma.md) for an ultrametric tree under a clocklike-distance assumption. UPGMA is currently a separate component, not an option in `infer_distance_tree`.
- **Branch-length and model fitting:** [fit lengths to distances](infer-distance-fit.md), [evaluate tree likelihood and fit parameters](infer-sequence-tree.md), or [compare substitution models](infer-sequence-comparison.md) on a supplied topology.
- **Search and support:** control [likelihood topology search](infer-sequence-search.md) or run [bootstrap inference](infer-sequence-bootstrap.md) separately from the main workflows.

<a id="distance-matrices"></a>

For matrix inputs, see the [shared distance-matrix requirements](infer-neighbor-joining.md#distance-matrices).

<a id="distance-diagnostics"></a>

For interpreting a tree's fit to distances, see [distance diagnostics](infer-distance-fit.md#distance-diagnostics).
