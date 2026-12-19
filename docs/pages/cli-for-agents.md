<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Automation and AI tools

Use the CLI for repeatable tree preparation, feature editing, inference, and
figure pipelines. Use the Python API when the task needs custom arrays, fitted
objects, multi-tree figures, or methods outside the installed CLI. Start with
the [workflow guides](command-line.md#learn-through-workflows) and their small
inputs before adapting a command to a larger dataset.

## Discover the installed interface

Read the installed help rather than assuming an option or model is available.
The framed introduction states assumptions, output types, and useful next steps;
method help supplies parameters and examples.
Each help page links to the relevant workflow and its example inputs. Names
such as `TREE.nwk` or `TRE.nwk` in help are placeholders for your own files;
use the downloadable [tree and TSV](cli-data.md#example-inputs) when following
the guides. Feature-based examples require those features on the input tree.

```bash
toytree --version
toytree --help
toytree anc-state ctmc --help
toytree annotate --list --json
toytree annotate node-pies --schema
```

Structured discovery is available for `io`, `draw`, `render`, `view`, `set-data`,
`load-data`, `get-data`, `prune`, `collapse`, `relabel`, `consensus`, `distance`, and `make-ultrametric` through `--schema`. `annotate`, `anc-state`, `root`, and `rtree` provide
`--list --json`, plus `--schema` on individual methods. Other commands have
`--help`; do not assume every command implements a schema. Use full command and
method names in generated scripts because prefixes can become ambiguous.

<span id="preserve-scientific-data-by-default"></span>

<span id="distinguish-tree-streams-from-figure-specifications"></span>

<span id="make-export-choices-explicitly"></span>

<span id="preview-without-breaking-tree-pipelines"></span>

## Keep pipeline outputs distinct

- Keep **metadata-preserving Newick** between tree operations. Use `io -x` for
  [plain Newick export](cli-trees.md#export-for-other-tools) at the end.
- Pipe **figure JSON** from `draw --spec` through `annotate` to `render`.
  Save it with `tee` when the figure needs replaying. Keep graphic and JSON
  outputs separate from the input tree; draw protects filesystem aliases after
  resolving format suffixes. Use `u` for upward and `un` for unrooted layouts.
  Explicit label formats use braces, require a feature, and reject incompatible
  values. See [drawing and validation](cli-figures.md#save-a-drawing).
- Import **feature JSON** from `get-data --json` with `load-data --from-json`.
  It is a data record, not a figure specification.
- Plain `view` produces terminal art. Use `view --pass-through` inside a tree
  pipeline so the preview goes to stderr while the tree continues on stdout.
  Use `-f` for tip columns and `-n` for incoming-branch selections; brace formats
  such as `--feature-format 'mass={:.1f}'` require a displayed column.
  Save previews to a separate path: overwriting the input tree is rejected.
  `--heavier` requires a predicate or node selection. Consult
  [preview routing and validation](cli-trees.md#preview-an-intermediate).
- `anc-state METHOD --results-dir` saves a bundle and still returns a tree. The result
  directory must be new or empty. Keep threshold checkpoints separate from it
  and from input/output tree paths. Follow the [analysis workflow](cli-analysis.md#keep-results-beyond-node-features).

Let diagnostics stay on stderr. Avoid `2>&1` in data pipelines, which would
mix diagnostic text into the next command's input. `-o -` selects stdout;
graphics sent there should be redirected to a file, not printed to a terminal.
Most single-tree commands select one tree from an input; use `io --index` to
choose a record explicitly. `consensus` consumes multi-tree input.
Consensus also accepts piped input without `-i`.

For data commands, omit `--nodes`, `--features`, or `--set` when unused; do not
emit an empty flag. `--dtype` parses assignment values and `--type` declares
interpretation. Table options belong with `--table`, even when set to defaults.
Use `get-data --json` and `load-data --from-json` for lossless transfer; text
formatting is for presentation. `--schema` describes dependencies, output modes,
and checks that require the tree. See the [data workflow](cli-data.md).

For `collapse`, `prune`, `relabel`, `consensus`, and `distance`, read the schema's
`contract` as well as its option list. It describes dependencies, selection,
tree-dependent checks, and publication. Repeated selectors and feature names
retain their documented deduplication behavior. These commands check output
paths before reading trees and publish complete results atomically, including
same-path output. Use a distinct result path for `distance` unless replacing
the input tree with a comparison result is intentional. See
[tree editing](cli-trees.md) and [comparison and consensus](cli-analysis.md).

## Make scripts fail visibly

These Bash examples use `set -euo pipefail`: stop on failures, reject unset
variables, and detect errors in any stage of a pipeline. Keep intermediate
trees when they make a long workflow easier to inspect or restart.

```bash
set -euo pipefail
mkdir -p runs
for seed in 101 102 103; do
  toytree rtree unittree -n 12 --seed "$seed" \
    | tee "runs/tree-${seed}.nwk" \
    | toytree draw -o "runs/tree-${seed}.svg"
done
```

Quote filenames and use distinct output paths per run. Use explicit seeds for
stochastic methods that expose them, and record the ToyTree version. When batch
jobs write result bundles, give each job its own new directory.

Exit status `0` means success. Invalid command syntax normally exits `2`;
runtime or data errors exit `1`. Interruptions exit `130`, and a broken output
pipe can exit `141`. Inspect stderr for the cause rather than retrying unchanged
input. In particular, a reconstruction collision calls for a new `--prefix` or
an intentional `--overwrite-features`, not silently discarding the old features.
For `anc-state`, inspect the method schema for model-specific controls and
observation requirements before constructing a command. A prefix protects
independent reconstructions; overwrite replaces their generated metadata too.
Use the bundle's `resolved_settings` for effective state order and sampler settings;
`settings` records the arguments passed to the Python API.

## Validate meaning, not just execution

For data workflows, inspect `get-data --metadata` after loading: `dtype`
describes representation, while `type` describes scientific interpretation.
Confirm the order of probability components before drawing pies or fitting a
model. Prefer stable names to node indices across rooting or pruning, since
indices may change. Tree operations retain supported resulting data, but the
algorithm determines what survives; consensus does not copy every input trait.

`prune` requires exactly one of `--nodes`, `--drop`, or `--clade`. Keep queries
select individual nodes; clade queries retain all descendants of their common
ancestor. Drop queries must select tips. Bare integers select indices; prefix
numeric names with `name:`. Keep/drop share a root policy: use `--require-root`
to retain the original root and `--include-stem` to retain its stem as well.
See [pruning and extraction](cli-trees.md#prune-or-extract-a-clade).

`collapse` requires explicit criteria. Use raw support units, and remember that
combined criteria select their union. Removed-node data are discarded; retained
values are not re-estimated. Tip order and root-to-tip distances are preserved,
but pairwise tip distances can change.

For figures, `annotate` appends instructions without reparsing the embedded tree.
Use indices, names, `idx:`, `name:`, or `~regex` for annotation selection; queries
select their union, and tip methods intersect matches with tips. `annotate --list
--json` lists methods and their capabilities; per-method `--schema` describes
arguments. Syntax checks run while appending; normal rendering resolves queries,
feature arrays, and source marks before export. Inspect the resulting drawing as well as the exit status. Save the
figure JSON to retain the embedded tree and drawing instructions; fonts and
dependency versions may affect the final graphic.
Pie markers display supplied probabilities; they do not perform inference.
The [ancestral-probability workflow](cli-figures.md#show-ancestral-probabilities)
uses posterior vectors generated by the [analysis workflow](cli-analysis.md#reconstruct-a-categorical-trait).

Use these focused guides when constructing a workflow:

| Task | Guide |
|---|---|
| <span id="choose-the-tree-simulation-model"></span>Generate trees and simulate branch rates | [Tree and rate simulation](cli-trees.md#generate-trees-and-rates) |
| Root, subset, or inspect an intermediate tree | [Tree preparation](cli-trees.md#root-and-subset) and [passthrough previews](cli-trees.md#preview-an-intermediate) |
| Keep nodes, drop tips, or extract a complete clade | [Pruning and extraction](cli-trees.md#prune-or-extract-a-clade) |
| Collapse weak or short internal branches | [Explicit criteria and union selection](cli-trees.md#collapse-internal-branches) |
| Export plain Newick or extended NHX | [Export for other tools](cli-trees.md#export-for-other-tools) |
| <span id="editing-and-inspecting-node-data"></span>Load typed traits and declare their interpretation | [Table loading](cli-data.md#load-values-and-declare-interpretation) |
| Inspect metadata or transfer lossless feature JSON | [Inspection](cli-data.md#inspect-values-and-metadata) and [export/reload](cli-data.md#export-and-reload-feature-records) |
| Compose annotation layers, legends, and replayable figures | [Figure pipelines](cli-figures.md#compose-and-replay-a-figure) |
| Display probabilities or node-height intervals | [Pies](cli-figures.md#show-ancestral-probabilities) and [intervals](cli-figures.md#intervals-and-tip-paths) |
| <span id="reconstruct-ancestral-states"></span>Reconstruct traits and save scientific results | [Analyses](cli-analysis.md) and [result bundles](cli-analysis.md#keep-results-beyond-node-features) |
| Export unambiguous branch groups for HyPhy | [Conjunctive reconstruction and tagged export](cli-analysis.md#export-branch-groups-for-hyphy) |

## Rename identifiers deliberately

Use [relabel](cli-trees.md#rename-node-labels) for name transformations and
headerless two-column rename maps. Names, `idx:`, `name:`, and `~regex` queries
resolve before renaming. Scope is tips by default; add `--all-nodes` for internal
names. Mapping entries override text transforms within the selection. Use
`--require-unique` when downstream software needs unique tip names, and
`--allow-unmatched` only when intentionally reusing a map containing extra names.
The CLI rejects missing delimiter parts and empty replacements. Keep markup
options for drawing labels; use `set-data` for intentional clearing and
`load-data` for general feature tables. Preserve metadata between steps and
finish with `io -x` when another tool needs plain Newick.

## Summarize collections deliberately

Use [consensus workflows](cli-analysis.md#summarize-a-tree-collection) for
collections with identical unique tip sets. Inference uses unrooted splits;
`-m 0.5` is inclusive and the default `-m 0` considers compatible minority
splits. Support is on a 0–1 scale. `--target` maps onto a supplied topology
and cannot be combined with `-m`. Add `--ultrametric` only with a rooted target
and rooted ultrametric sources; height summaries do not change target ages.
Request scalar numeric features explicitly, respecting their ownership and
interpretation. Probability vectors and categorical codes are not numeric
measurements. Preserve metadata between steps; finish with `io -x` for plain
Newick exports. Discover flags with `consensus --schema` or `--help`.

## Compare trees with an explicit metric

Follow the [comparison workflow](cli-analysis.md#compare-trees). Use `distance
--list --json` for metric capabilities and `distance --schema` for arguments.
Require matching unique tip sets; prune explicitly when biologically appropriate.
RF and generalized RF ignore lengths; branch-score requires comparable length
units. Normalization is explicit and unavailable for matching-split, branch-score,
and quartet modes. Undefined quartet scores are JSON null, not zero. Counts
remain counts in similarity mode. Check the required quartet count before raising
`--max-quartets` beyond its 1,000,000 default. Results are numbers, tables, or JSON;
continue with downstream summaries rather than tree-consuming commands.

## Aligning tips and estimating dates

Use [the time-tree workflow](cli-analysis.md#align-tips-or-fit-a-time-tree).
`make-ultrametric` defaults to extending terminal edges; do not describe this as
statistical dating. For model fits, root the tree first, assume contemporaneous
tips, and choose the model explicitly. Use `--list --json` and `--schema` to inspect
capabilities and applicable controls without importing fitting implementations.

Use `-c idx:-1=AGE` for an explicit root calibration, or `name:CLADE=MIN-MAX`
for a named internal node. Without calibrations, root age 1 defines relative
time. Never invent calibration units or imply automatic penalty selection.
`discrete` requires `-k`; `relaxed`, `uncorrelated_lognormal`, and `correlated`
require a supplied `-l`. Preserve each model's documented validation scope;
`relaxed` is compatibility-only.

Save `--report fit.json` and inspect `fit_usable` and `failure_reasons`.
Completed unusable fits save requested reports but exit unsuccessfully with no
output tree. Do not continue pipelines after failure. `--stats` writes summaries
to stderr; `--full` and execution-time `--json` were removed. Use
metadata-preserving Newick between commands and `io -x` for final plain export.
The input root stem is preserved, excluded from fitting, and not an inferred age.


## Select and publish tree exports

Use `io --schema` to inspect export modes and restrictions. Plain `io` preserves
ToyTree metadata; `-m` exports extended NHX, and `-x` exports plain Newick retaining
support and lengths. `-x -s -l` keeps topology and tip names only. `-I` controls
input labels; `-L` selects output labels. These are separate decisions.

`io` exports one record; use a nonnegative `--index` for collections. Default
selection warns when it chooses the first tree. Use `--nexus` for NEXUS on
stdout, or a `.nex`/`.nexus` output suffix for files. Filenames are not rewritten.
CLI file publication is atomic after serialization, including same-path exports.
Errors emit no partial tree and leave an existing destination unchanged before
replacement. See [selection and safe export](cli-trees.md#select-and-safely-save-one-tree).

### Simulate portable branch records

Use `rtree --list --json` and `rtree METHOD --schema` to discover units,
conditioning, and generated features. Follow the [tree and rate workflow](cli-trees.md#generate-trees-and-rates).
Root the time tree before rate simulation. Save it for independent replicates;
feeding a phylogram back into rate simulation treats its current distances as
durations. `--prefix` separates feature names but does not change that rule.
Existing generated names are errors unless `--overwrite-features` is explicit;
that option also removes stale model-specific fields within the namespace.
Keep metadata Newick so edge ownership and category ordering survive transport.
Simulation annotations describe the original run, not values recomputed by later
rooting or topology edits. Numerical failures must not be treated as usable trees.

### Rooting and saved scores

Use [rooting workflows](cli-trees.md#root-and-subset) and `root METHOD --schema`
to check method assumptions and defaults. Resolve numeric names with `name:`;
multiple outgroup queries identify a valid split, not independent operations.
Use `--store-scores --prefix RUN` when retaining MAD or DLC diagnostics.
Colliding fields or metadata declarations require a different prefix or explicit
`--overwrite-features`. Without `--store-scores`, existing score fields are
preserved. Prefix/overwrite flags require storage. Summary statistics go to
stderr with `--stats`; scientific warnings remain visible independently.
Root before branch-rate simulation: rooting does not recalculate its saved
measurements. MAD and DLC weights are not posterior probabilities.
