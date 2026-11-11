<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# CLI workflow directory

The pipeline cookbook is now organized by task under **Command Line**. Start
with [Getting started](command-line.md), or follow a workflow below. These links
also preserve the destinations of older cookbook bookmarks.

<span id="pipeline-rules-of-thumb"></span>
<span id="text-pipelines"></span>
<span id="tree-transport"></span>
## Trees and export

[Working with trees](cli-trees.md) covers preparation and metadata-preserving
pipelines. [Export for other tools](cli-trees.md#export-for-other-tools) compares
plain Newick, extended NHX, and metadata-preserving output.

<span id="inspect-intermediate-trees"></span>
<span id="inspecting-intermediate-results"></span>
Use [passthrough previews](cli-trees.md#preview-an-intermediate) to inspect a tree
without breaking the pipeline.

<span id="toytree-io-at-export-boundaries"></span>
<span id="nhx-like-metadata-workflows"></span>
For advanced comment syntax, see [writing trees](write_trees.md).

<span id="simulate-and-display-branch-rates"></span>
<span id="root-and-display-candidate-scores"></span>
See [tree and rate simulation](cli-trees.md#generate-trees-and-rates) and
[rooting](cli-trees.md#root-and-subset) for tree-preparation examples.

<span id="json-outputs-for-scripting"></span>
<span id="node-values-metadata-and-portable-json"></span>
## Data

[Loading and inspecting data](cli-data.md) includes a downloadable TSV,
interpretation metadata, and lossless JSON export/import.

<span id="ancestral-state-reconstruction-pipelines"></span>
<span id="distance-json"></span>
<span id="model-summaries-on-stderr"></span>
<span id="single-feature-namevalue-output"></span>
## Analyses

[Running analyses](cli-analysis.md) covers reconstructed features, saved result
bundles, tree comparisons, and conjunctive branch tags for HyPhy.

<span id="reusable-figure-pipelines"></span>
<span id="add-ancestral-state-pies"></span>
## Figures

[Drawing and annotating](cli-figures.md) demonstrates tracks, legends, ancestral
pies, intervals, tip paths, and saved specifications passed to `render`.
Use [annotation selectors](cli-figures.md#select-nodes-and-edges) to highlight
matching tips, nodes, or edges while keeping the embedded tree unchanged.

## Automation

[Automation and AI tools](cli-for-agents.md) covers discovery, reliable shell
scripts, batches, and output routing.

## Time trees

See [aligning tips and fitting time trees](cli-analysis.md#align-tips-or-fit-a-time-tree)
for terminal-edge extension, age calibrations, saved diagnostics, and drawing.
Root before fitting. Keep the fitted metadata-preserving tree in pipelines;
export plain Newick with `io -x` at the end.
