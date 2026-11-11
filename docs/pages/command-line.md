<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Getting started with the CLI

Use `toytree` from a terminal to prepare trees, attach data, run analyses, and
make figures. Commands compose into shell pipelines, so the same workflow can
be repeated for a new dataset or run automatically from a script.

With [ToyTree installed](installation.md), generate a tree and save a drawing:

```bash
toytree rtree unittree -n 12 --seed 123 \
  | toytree draw -o tree.svg
```

This writes `tree.svg` in the current directory. Add `--open` to `draw` to open
the saved graphic in its default application. Use `view` for a quick terminal
preview instead of a graphic.

<span id="more-pipeline-examples"></span>

## Learn through workflows

| I want to… | Start here |
|---|---|
| Generate, root, prune, or export a tree | [Working with trees](cli-trees.md) |
| Attach traits and inspect their interpretation | [Loading and inspecting data](cli-data.md) |
| Save a figure, add tracks or pies, and replay it | [Drawing and annotating](cli-figures.md) |
| Reconstruct ancestors or compare trees | [Running analyses](cli-analysis.md) |
| Write scripts or guide an AI tool | [Automation and AI tools](cli-for-agents.md) |

Each guide uses small, downloadable inputs and runnable shell examples. The
linked API tutorials explain the scientific methods and drawing tools in depth.

<span id="cli-conventions"></span>

<span id="input-defaults-to-stdin-when-piped"></span>

<span id="metadata-preserving-text-pipelines"></span>

## Files, pipes, and output types

Use `-i` to read a file. Most tree commands read stdin when input is piped;
`-i -` explicitly selects stdin. Save output with `-o`, shell redirection (`>`),
or `tee` to keep an intermediate while continuing the pipeline:

```bash
toytree rtree unittree -n 8 --seed 123 -o example.nwk
toytree root midpoint -i example.nwk \
  | tee rooted.nwk \
  | toytree view
```

The terminal shows a tree; `rooted.nwk` retains the tree for later commands.
Tree-producing commands write **metadata-preserving Newick** by default, carrying
supported feature values, types, state order, and node/edge ownership. Keep this
format between ToyTree operations. Use [`io -x`](cli-trees.md#export-for-other-tools)
when exporting plain Newick to another program.

Check what a command produces before connecting it to another:

| Output | Producer | Next step |
|---|---|---|
| Tree text | `rtree`, `root`, `load-data`, `anc-state`, … | Another tree operation, `view`, `draw`, or `io` |
| Terminal preview | `view` | Read it; use `--pass-through` to also forward a tree |
| Table or feature JSON | `get-data` | Inspect a table; restore JSON with `load-data --from-json` |
| Figure JSON | `draw --spec`, `annotate` | Another `annotate` layer or `render` |
| Graphic | `draw`, `render` | View or publish the saved SVG, PDF, PNG, or HTML |
| Result bundle | `anc-state --results-dir` | Inspect saved tables and structured results; tree output remains separate |

Diagnostics go to stderr, keeping data on stdout usable by the next command.
`draw` requires an output choice; a bare `draw` does not print a terminal tree.

<span id="unambiguous-command-prefixes"></span>

<span id="discovery-and-migration"></span>

## Find options when you need them

```bash
toytree --help
toytree root --help
toytree root outgroup --help
toytree annotate node-pies --help
```

Help groups related options, provides examples, and links to the relevant
workflow page and its inputs. Full command names are
recommended in scripts. Unambiguous top-level prefixes, such as `toytree get`,
are convenient interactively. See [machine discovery](cli-for-agents.md#discover-the-installed-interface)
for the commands that also expose JSON schemas.

<span id="command-overview"></span>

## Command index

<!-- The anchors keep links to the former single-page guide useful. -->
| Command | Workflow | API tutorial |
|---|---|---|
| <span id="rtree"></span>`rtree` | [Simulate trees and inspect rate records](cli-trees.md#generate-trees-and-rates) | [Random trees](random-trees.md) |
| <span id="root"></span>`root` | [Root, inspect scores, and subset](cli-trees.md#root-and-subset) | [Rooting](rooting.md) |
| <span id="collapse"></span>`collapse` | [Collapse internal branches](cli-trees.md#collapse-internal-branches) | [Collapsing nodes](mod-collapse.md#collapse_nodes) |
| <span id="prune"></span>`prune` | [Prune or extract](cli-trees.md#prune-or-extract-a-clade) | [Pruning](mod-prune.md) |
| <span id="relabel"></span>`relabel` | [Rename node labels](cli-trees.md#rename-node-labels) | [Node data](core-data.md#rename-node-labels) |
| <span id="view"></span>`view` | [Preview tip columns, highlight branches, and forward trees](cli-trees.md#preview-an-intermediate) | [Node data](core-data.md) |
| <span id="use-toytree-io-for-explicit-export"></span><span id="io"></span>`io` | [Select and export trees](cli-trees.md#export-for-other-tools) | [Writing trees](write_trees.md) |
| <span id="python-loading-and-compatibility"></span><span id="load-data"></span>`load-data` | [Load tables or feature JSON](cli-data.md#load-values-and-declare-interpretation) | [Data and pandas](data-pandas.md) |
| <span id="set-data"></span>`set-data` | [Edit values and metadata](cli-data.md#edit-one-feature) | [Node data](core-data.md) |
| <span id="get-data"></span>`get-data` | [Inspect or format values](cli-data.md#inspect-values-and-metadata) | [Node data](core-data.md) |
| <span id="draw-render-or-prepare-a-figure"></span>`draw` | [Save a drawing](cli-figures.md#save-a-drawing) | [Drawing basics](drawing-basics.md) |
| <span id="annotate-and-render-compose-a-figure"></span>`annotate` | [Compose and select layers](cli-figures.md#select-nodes-and-edges) | [Annotations](annotate-intro.md) |
| <span id="render-saved-specifications"></span>`render` | [Replay a saved figure](cli-figures.md#compose-and-replay-a-figure) | [Rendering](rendering.md) |
| <span id="tree-output-and-result-bundles"></span><span id="threshold-storage-and-continuation"></span><span id="anc-state"></span>`anc-state` | [Reconstruct traits and save results](cli-analysis.md#keep-results-beyond-node-features) | [Ancestral reconstruction](pcm-ancestral-state-reconstruction.md) |
| <span id="distance"></span>`distance` | [Compare trees](cli-analysis.md#compare-trees) | [Tree comparison metrics](distance-tree.md) |
| <span id="make-ultrametric"></span>`make-ultrametric` | [Time trees](cli-analysis.md#align-tips-or-fit-a-time-tree) | [Ultrametric trees](make-ultrametric.md) |
| <span id="consensus"></span>`consensus` | [Collection summaries](cli-analysis.md#summarize-a-tree-collection) | [Consensus](infer-consensus.md) |

`set-node-data` and `get-node-data` are also accepted entrypoints; use the
shorter names above in new workflows.

<span id="probabilities-intervals-and-tip-paths"></span>
For the former annotation section, see [pies](cli-figures.md#show-ancestral-probabilities)
and [intervals and paths](cli-figures.md#intervals-and-tip-paths).
