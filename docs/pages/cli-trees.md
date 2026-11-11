<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Working with trees

Tree commands connect naturally: generate or read a tree, change its rooting or
tip set, inspect it, and choose an export format. This page uses
[tree.nwk](cli-assets/tree.nwk) and the trait-bearing
[annotated.nwk](cli-assets/annotated.nwk) created in the
[data guide](cli-data.md). Save them in your working directory.

`collapse`, `prune`, and `relabel` check option combinations, selector syntax,
and output paths before reading a tree. Names and indices are then resolved
against that input, so malformed queries fail early and unmatched names still
produce useful errors. Their `--schema` output describes selection rules and
checks that depend on the tree.

These tree editors allow `-i tree.nwk -o tree.nwk`: the complete result is
serialized before the file is replaced. A failed edit leaves the existing file
unchanged. Omit `-o` or use `-o -` to continue a pipeline; summaries from
`--stats` go to stderr.

## Root and subset

Root the example above the clade containing `a` and `b`, keep four tips, and
save both the resulting tree and a drawing:

```bash
toytree root outgroup -i annotated.nwk -n a b \
  | toytree prune -n a b c d \
  | tee subset.nwk \
  | toytree draw -o subset.svg
```

Queries select names or groups of nodes. Pruning retains their connecting
structure and combines collapsed branch lengths. Node indices can change after
these operations; names are easier to follow across a pipeline. To change those
names explicitly:

```bash
toytree relabel -i subset.nwk --prepend species_ -o renamed.nwk
```

`root` also provides `midpoint`, `mad`, `dlc`, and `unroot`. Choose the method
for its assumptions: midpoint rooting suits clock-like trees with contemporaneous
tips; outgroup rooting uses a specified split. See the [rooting tutorial](rooting.md)
for method comparisons and [pruning](mod-prune.md) for branch-length behavior.

Root queries support `idx:`, `name:`, and `~regex`; bare integers select indices.
Use `name:001` for a numeric tip name. Multiple queries must describe a valid
outgroup split, rather than a union of independently rooted branches.

MAD needs a binary underlying topology and at least three tips. Save its scores
only when you want to inspect or plot candidate edges:

```bash
toytree root mad -i annotated.nwk --store-scores --prefix rooting --stats \
  | toytree draw --edge-colors rooting_MAD --edge-colormap Blues -o mad.svg
toytree root --list --json
toytree root mad --schema
```

`--stats` prints a summary to stderr. `--store-scores` adds edge features;
`--prefix rooting` names them `rooting_MAD` and `rooting_MAD_root_prob`. Existing
score values and metadata cause an error unless you select a different prefix
or explicitly use `--overwrite-features`. Without score storage, existing fields
are left untouched. DLC uses the same policy for `DLC` and `DLC_root_prob`.
Both methods' normalized weights are descriptive, not posterior probabilities.
See [MAD](mod-rooting-mad.md) and [gene-tree rooting](mod-rooting-dlc.md) for
assumptions and diagnostics. DLC candidate indices refer to its unrooted search
tree; indices on the returned tree can differ.

Rerooting preserves tip-to-tip distances and relocates registered edge features.
It can remove a former root and its node data and stem. It does not recompute
arbitrary rates, durations, or directional endpoint measurements; choose the
root before simulating branch rates.

## Rename node labels

`relabel` changes names while retaining topology, branch lengths, support, and
other node data. It transforms tips by default. Use `--all-nodes` to include
internal nodes and the root, and `--nodes` to restrict either scope. Queries
use the same `idx:`, `name:`, and `~regex` conventions as pruning; `name:001`
selects a numeric name, while bare `001` selects index 1.

```bash
toytree relabel -i annotated.nwk -n a b -p species_ --stats -o selected-names.nwk
toytree relabel -i selected-names.nwk --italic | toytree draw -o renamed.svg
```

For explicit replacements, provide a **headerless TSV** with a selector and new
name on each row. Quoted fields preserve tabs and spaces; additional columns
are ignored. Each selector must identify exactly one tip. Use indices to
distinguish duplicate names. Duplicate rows and overlapping assignments fail.
The following creates a small mapping and exports a renamed tree:

```bash
printf 'a\tSpecies A\nb\tSpecies B\n' > names.tsv
toytree relabel -i annotated.nwk -m names.tsv --require-unique \
  | toytree io -x -o renamed-plain.nwk
```

Unmatched mapping names are errors unless `--allow-unmatched` explicitly permits
skipping them with a warning. Mappings resolve against original names and only
apply within the selected scope. Their replacements override other transforms,
including markup. Use `load-data` or `set-data -f name` to assign internal names
or deliberately clear names.

Delimiter indices are zero-based; negative indices count from the end. Requested
parts must exist. Here a prefix gives each name three parts before retaining the
first and last:

```bash
toytree relabel -i tree.nwk -p 'sample|batch|' \
  | toytree relabel -d '|' --delim-idxs 0 -1 --delim-join _ \
  | toytree io -x -o shortened.nwk
```

The fixed transformation order is split/select/join, `--strip`, `--stripleft`,
`--prepend`, `--append`, `--italic`, `--bold`, then mapping overrides. Stripping
removes any characters in the supplied set, not an exact prefix or suffix.
Bulk transforms skip empty input names; empty replacements are errors.
`--italic` and `--bold` store markup in names, so use them when preparing drawing
labels, rather than identifiers for other tools. Duplicate resulting names are
allowed unless `--require-unique` checks the entire resulting tip set.

Python's `tree.relabel(...)` stages changes before assignment, including with
`inplace=True`. Use `strict=True` to reject empty replacements and missing
delimiter parts as the CLI does; the Python default retains its historical skip
behavior. `allow_unmatched=False` makes unmatched mappings errors in Python.
See [node data](core-data.md#rename-node-labels) for API examples.

Mapping files are checked before the tree is read, including duplicate queries
and malformed `idx:` or regular-expression selectors. Matching and overlap
checks use the original tree. Empty names can be addressed explicitly with
`name:`; checks on replacement names apply to selected nodes.

## Prune or extract a clade

Choose exactly one selection mode. `--nodes` keeps individual nodes and the
structure connecting them; `--drop` removes tips; `--clade` keeps every descendant
of the selected nodes' common ancestor. On the example tree, keeping `a c`
retains two tips, while extracting their clade retains `a b c d`:

```bash
toytree prune -i annotated.nwk --nodes a c -o kept.nwk
toytree prune -i annotated.nwk --clade a c \
  | tee clade.nwk \
  | toytree draw -o clade.svg
toytree prune -i annotated.nwk --drop '~^[efgh]$' --stats \
  | toytree io -x -o dropped-plain.nwk
```

All modes accept names, integer indices, `idx:`, `name:`, and `~regex`, resolve
against the input tree, and deduplicate overlapping matches. Use `name:001` for
a numeric name; bare `001` means index 1. Unmatched queries are errors. Dropping
internal nodes, the root, or every tip is an error. With `--nodes`, an internal
node is kept individually and may become a tip; use `--clade` to keep its descendants.

Keep/drop modes use the retained nodes' common ancestor as the new root by
default. `--require-root` retains the original root and connecting paths.
`--include-stem` independently retains the returned root's original incoming
length, rather than the whole path above it; the default stem is zero.

```bash
toytree prune -i annotated.nwk -n a c --require-root --include-stem \
  -o root-retained.nwk
```

Retained tips keep their relative order. Suppressed branch lengths are added to
retained paths, preserving distances among retained nodes. For keep/drop only,
`--not-preserve-dists` discards those lengths. Clade extraction leaves all lengths
within the clade unchanged and rejects `--require-root` and `--not-preserve-dists`.
Surviving values and metadata remain; removed-node annotations are discarded
without averaging or transferring support and other features.

Python `drop_tips` retains the original root and its stem by default. The CLI's
keep/drop modes share the `prune` root policy described above. See the
[pruning and extraction tutorial](mod-prune.md) for illustrated Python examples.

## Collapse internal branches

Remove weakly supported branching distinctions while retaining every tip:

```bash
toytree collapse -i annotated.nwk --min-support 90 --stats \
  | tee collapsed.nwk \
  | toytree draw --edge-labels support -o collapsed.svg
toytree io -i collapsed.nwk -x -o collapsed-plain.nwk
```

Support thresholds use the stored units: `90` means 90, not 0.90. Only support
strictly below the threshold is collapsed; equality and missing support remain.
For short branches or explicit internal-node selections:

```bash
toytree collapse -i annotated.nwk --min-dist 0.001 -o short-collapsed.nwk
toytree collapse -i annotated.nwk --nodes idx:8 idx:9 --stats -o selected-collapsed.nwk
```

At least one criterion is required. Combine `--nodes`, `--min-support`, and
`--min-dist` to collapse their **union**; omitted thresholds do nothing.
Selectors accept names, indices, `idx:`, `name:`, and `~regex`; several names
select individual nodes, not their common ancestor. Explicit tip or root
selections are errors, and thresholds exclude both. Use `get-data -f name support`
to inspect the current indices before selecting nodes.

Children keep their relative order and inherit the removed branch's length,
preserving root-to-tip distances and the root stem. Pairwise tip distances can
change. Surviving nodes retain their data and metadata; removed nodes' features
are discarded without aggregating support or other values onto their children.
See [collapsing nodes](mod-collapse.md#collapse_nodes) for Python examples and
branch-length illustrations.

## Preview an intermediate

`view` prints a terminal tree with optional tip columns and highlighted branches.
Its `--pass-through` mode sends the preview to stderr and the tree to stdout,
allowing inspection inside a pipeline:

```bash
toytree view -i annotated.nwk --features sample_id habitat mass \
    --feature-format 'mass={:.1f}' --heavy 'habitat=forest' --pass-through \
  | toytree draw --tip-labels-colors habitat --tip-labels-colormap Set2 \
      -o inspected.svg
```

The preview does not change data or drawing settings, including when you
ladderize the display. Add `-o preview.txt` to `view --pass-through` to save the
preview separately. Without passthrough, `view` ends the tree pipeline with text
art. Preview files cannot overwrite the input tree, including through a symlink
or hardlink. `--pass-through -o -` is rejected because both outputs would use
stdout.

Use `-f` for tip-feature columns and `-n` to highlight incoming branches by
original node index, name, `idx:`, `name:`, or `~regex`. Selections combine with
`--heavy` by union. Unmatched selectors are errors; a predicate matching no nodes
is valid. The root has no incoming branch and produces a warning if selected.
Use `--heavier` with either selection option for stronger glyphs.

```bash
toytree view -i annotated.nwk -f idx mass --feature-format 'mass={:.1f}' \
    -n idx:0 --heavy 'habitat=forest' --heavier
```

Column and tip-label formats use Python braces such as `{:.1f}`, unlike
`get-data --float-format`, which uses printf syntax such as `%.1f`. Each column
format must name a displayed feature, and duplicate columns or formats are
errors. Missing values bypass formatting; `--missing '?'` makes them visible.
Unquoted `nan` or `null` in equality predicates selects missing values; quote a
literal string, for example `--heavy 'habitat="forest"'`. Categorical metadata
resolves unquoted label types. Containers cannot be used as branch predicates.

Option dependencies, selector and format syntax, width, and destinations are
checked before input is read. Feature existence, selection matches, typed
comparisons, and format applicability are checked against the tree. A preview
must fit within 1,000,000 terminal cells. `--width` must exceed 1 and targets the
actual preview terminal, or a deterministic size when redirected; long labels
may overflow it with a warning. Text controls are escaped. Prune the tree or
shorten displayed columns if a preview is too large.

Use `view --schema` for the routing and validation contract, and
`get-data --metadata` to inspect
[feature interpretation](cli-data.md#inspect-values-and-metadata).

## Generate trees and rates

For small examples, `rtree unittree` makes an ultrametric tree of a chosen height.
Here branch-rate simulation adds a `rate` feature that is used to color the
branches in the saved drawing:

```bash
toytree rtree unittree -n 20 --treeheight 5 --seed 123 \
  | toytree rtree simulate-branch-rates \
      --model uncorrelated-lognormal --mean-rate 0.01 --sigma 0.5 --seed 456 \
  | toytree draw --edge-colors rate --edge-colormap Blues -o rates.svg
```

Choose other generators with `toytree rtree --help`. `bd-process` simulates
forward births and deaths until a stopping condition; `bd-conditioned` draws a
reconstructed tree with a fixed tip count and crown or origin age. Their
conditioning differs. Both use `-b` and `-d` for birth and death rates per lineage
per time unit. The [random-tree tutorial](random-trees.md) explains these models
and the available coalescent and topology generators.

Choose the root **before** simulating branch rates. The saved `time`, `rate`,
and `expected_substitutions` features belong to edges; autocorrelated models also
save `start_rate` and `end_rate`. These record the original simulation. Later
rooting does not recalculate durations, combine rates, or reverse endpoint values.
Discrete `rate_category` values retain their integer category order and weights
in metadata.

Save a time tree when you need independent replicates. Each rate simulation reads
the current branch lengths as durations, even when you choose a new prefix:

```bash
toytree rtree unittree -n 8 --treeheight 5 --seed 123 -o times.nwk
toytree rtree simulate-branch-rates -i times.nwk --model discrete \
  --category-rates 0.005 0.02 --category-weights 0.7 0.3 --seed 17 \
  --prefix trial -o trial.nwk
toytree get-data -i trial.nwk -f trial_rate_category --metadata
toytree rtree --list --json
toytree rtree simulate-branch-rates --schema
```

`--prefix trial` names the outputs `trial_rate`, `trial_time`, and so on;
it still converts `dist`. Existing attributes or metadata under any of the six
reserved output names are rejected. `--overwrite-features` explicitly replaces
that namespace, including obsolete fields from a different model, while
preserving unrelated data. Use a nonempty identifier for the prefix.

Finite parameters can still exceed numerical precision when combined. Such
simulations fail without publishing a tree; rescale the units or model parameters.
Method help and schemas describe the required sampling and conditioning controls.

## Export for other tools

Keep metadata-preserving Newick while working in ToyTree. At the end, use `io`
to choose what the next program can read:

| Goal | `io` options | What is retained |
|---|---|---|
| Save a ToyTree intermediate | Default | Supported values, types, and scientific metadata |
| Export extended NHX | `-m` | Feature comments, with reduced type/metadata fidelity |
| Export plain Newick | `-x` | Topology, tip names, support, and branch lengths |
| Omit support | `-x -s` | Topology, tip names, and branch lengths |
| Omit lengths | `-x -l` | Topology, tip names, and support |
| Export topology only | `-x -s -l` | Topology and tip names |

```bash
toytree io -i annotated.nwk -o saved.nwk
toytree io -i annotated.nwk -o saved.nex
toytree io -i annotated.nwk -m -o extended.nhx
toytree root midpoint -i annotated.nwk | toytree io -x -o plain.nwk
toytree io -i annotated.nwk -x -s -l -o topology.nwk
```

The `.nex` and `.nexus` suffixes select NEXUS, ignoring case. For NEXUS on
stdout, supply `--nexus`; `-o -` otherwise writes Newick. Output filenames are
used exactly, without changing their suffix. `-L name` selects existing internal node names
instead of support on output; `-I name` controls how internal labels are read on
input. These are separate choices. For tagged branch groups such as `a{forest}`,
see the [HyPhy workflow](cli-analysis.md#export-branch-groups-for-hyphy).

Extended NHX is not plain Newick. It keeps feature comments but cannot guarantee
ToyTree's full typed round trip. See [writing trees](write_trees.md) for metadata
representation and custom comment syntax, or `toytree io --help` for export flags.


### Select and safely save one tree

`io` exports one tree. For a collection it uses the first record with a warning;
`--index 0` explicitly selects that record without the warning. Select another
record by its nonnegative, zero-based index:

```bash
printf '%s\n' '((a:1,b:1):1,c:2);' '((a:1,c:1):1,b:2);' > collection.nwk
toytree io -i collection.nwk --index 1 -o selected.nwk
toytree io -i selected.nwk --nexus -o - > selected.nex
toytree io --schema
```

File output is fully serialized before an atomic replacement. Input and output
may be the same path; validation, serialization, or temporary-write failures
leave an existing destination unchanged. The shared CLI tree writer gives the
same protection to `root` and `rtree`. This guarantee concerns CLI exports,
not every Python method that writes a file.

Custom comment syntax uses separate input and output options. Delimiters and
assignment tokens must be nonempty and different. Output packing must also be
nonempty and differ from both. Empty prefixes remain valid, and an empty input
unpack token disables list unpacking. Standard NHX syntax such as an `&&NHX:`
prefix and a colon delimiter is supported; see [writing trees](write_trees.md).
`--schema` describes export modes, defaults, inference rules, and restrictions
without loading tree data or scientific implementations.
