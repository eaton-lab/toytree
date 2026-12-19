<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Running analyses

Analysis commands consume trees with observations attached as features. They
return a tree, a comparison value, or a structured result, depending on the
command. Model assumptions and interpretation belong in the linked API
tutorials; this page shows how to connect inputs and outputs in the shell.

Download [annotated.nwk](cli-assets/annotated.nwk), or create it with the
[data workflow](cli-data.md). It contains eight tips with categorical `habitat`
and continuous `mass` observations. These are small illustrative data, not a
biological study.

## Reconstruct a categorical trait

First inspect the observations and their state order, then fit an equal-rates
CTMC and save both the annotated tree and a result bundle:

```bash
toytree get-data -i annotated.nwk -f habitat --metadata
toytree anc-state ctmc -i annotated.nwk --feature habitat --nstates 2 \
  --model ER --results-dir results/ctmc --stats -o ancestral.nwk
```

`ancestral.nwk` retains the observations and adds `habitat_anc` states and
`habitat_anc_posterior` probability vectors. The declared state order travels
with those vectors. Use them directly for a table or drawing:

```bash
toytree get-data -i ancestral.nwk -f habitat_anc_posterior --long \
  -o posterior.tsv
toytree draw -i ancestral.nwk --node-labels habitat_anc -o states.svg
```

For uncertainty pies and a legend, continue to
[drawing ancestral probabilities](cli-figures.md#show-ancestral-probabilities).
A generated [ancestral.nwk](cli-assets/ancestral.nwk) is provided for that guide.
The [CTMC tutorial](pcm-asr-discrete-ctmc.md) explains model selection, root
settings, and posterior interpretation. Internal observations, if present,
constrain this reconstruction; this example supplies observations only at tips.

## Keep results beyond node features

`--results-dir` must point to a new or empty directory. For the CTMC example it
contains an annotated `tree.nwk`, a versioned `results.json`, `nodes.tsv`, and
method-specific tables. The JSON retains model settings, the output-feature
mapping, scientific fit results, and a file manifest. Requested API settings and
resolved fit settings are recorded separately, including inferred state order.
`--stats` prints a concise
summary to stderr; the tree stream remains usable in a pipeline.

Other methods save their own outputs: joint probabilities, covariance matrices,
parameter tables, or chain diagnostics. PIC saves reconstruction results without
inventing a model fit. Threshold `--storage-path` separately owns raw draws and
resumable checkpoints; see the [threshold tutorial](pcm-asr-discrete-threshold.md)
for sampling and convergence guidance. An incomplete run produces no reconstructed
tree; its checkpoints remain available for continuation. A completed run can still
warn about mixing or probability precision. Such warnings remain visible without
`--stats`.

Output names are checked before fitting where they can be resolved, including
the response in a PGLS formula. `-p/--prefix` keeps separate reconstructions;
`--overwrite-features` intentionally replaces the generated values and their
metadata. Other observations and metadata remain intact. Prefixes begin with a
letter and contain letters, digits, or underscores.

Tree files are fully serialized before atomic replacement, including when input
and output use the same path. Keep result and checkpoint directories separate
from each other and from the input/output tree. Stdout is emitted after requested
files are saved. This is per-file atomic publication, not a transaction across
multiple destinations.

## Reconstruct a continuous trait

Fit Brownian motion to the same tips' mass values:

```bash
toytree anc-state continuous -i annotated.nwk --feature mass --model BM \
  --results-dir results/bm -o mass-anc.nwk
toytree get-data -i mass-anc.nwk -f mass_anc mass_anc_var -H
```

The output features are conditional means and variances. These variances are
uncertainty in trait estimates, not node-age intervals for `annotate node-bars`.
Use `-p/--prefix` to keep multiple reconstructions on a tree; existing generated
features are protected unless `--overwrite-features` is supplied. See
[continuous reconstruction](pcm-asr-continuous.md) for model assumptions.

## Compare trees

`distance` compares two trees with identical, unique, nonempty tip names. It
returns a number, a metric-value table, or JSON. Discover the available scores
without loading trees:

```bash
toytree distance --list
```

Generate two trees and compare their unrooted splits with normalized
Robinson–Foulds distance:

```bash
toytree rtree random-topology -n 8 --seed 123 -o first.nwk
toytree rtree random-topology -n 8 --seed 456 -o second.nwk
toytree distance -i first.nwk -j second.nwk --metric rf --normalize \
  --json -o distance.json
```

RF is the default, and raw distances are the default for all RF-family methods.
`--normalize` applies to RF and information distances; matching-split distance
(`rfg_ms`) does not support normalization and requires binary unrooted topology.
Support annotations and root placement do not weight these comparisons.

Use branch-score when lengths matter. Its units match the input lengths, and
terminal branches contribute. The following compares the same topology with
one changed terminal length: RF is zero and branch-score is one.

```bash
printf '%s\n' '((a:1,b:1):1,(c:1,d:1):1);' > length-first.nwk
printf '%s\n' '((a:2,b:1):1,(c:1,d:1):1);' > length-second.nwk
toytree distance -i length-first.nwk -j length-second.nwk
toytree distance -i length-first.nwk -j length-second.nwk -m branch-score
cat first.nwk | toytree distance -j second.nwk --json -o piped-distance.json
```

Quartet comparisons distinguish conflicting relationships from unresolved ones.
Request one named score or a table of all counts and scores:

```bash
toytree distance -i first.nwk -j second.nwk -m quartet \
  -q steel_and_penny -s
toytree distance -i first.nwk -j second.nwk -m quartet-all -o quartets.tsv
```

Undefined ratios are `nan` in text and `null` in JSON; they do not mean zero
distance. Quartet scores already have their own definitions and do not accept
`--normalize`. Symmetric divergence ranges from 0 to 2; its similarity
complement can be negative.

Exact enumeration grows as *n choose 4*. The CLI stops above 1,000,000 quartets
before enumeration; raising `--max-quartets` deliberately permits more work.
For example, 100 tips require 3,921,225 quartets. Python has no imposed limit.

These outputs are comparison results, not trees to feed into `draw`. Select
records from collections first with `io --index`; distance otherwise compares
the first tree with a warning. See [tree distances](distance-tree.md),
[branch-score](distance-branch-score.md), and [quartet comparisons](distance-quartets.md)
for the method assumptions and definitions.

Use `distance --list --json` for metric capabilities and `distance --schema`
for option dependencies, output conventions, and checks that need the trees.
Invalid option combinations and text formats fail before reading input; JSON
output ignores text formatting. Results and metric listings share atomic file
output. Using an input path as `-o` is supported, but replaces that tree with
the comparison result, so normally choose a separate result file.

## Export branch groups for HyPhy

The conjunctive rule labels an ancestor only when all descendant tips share a
state. It is a deterministic grouping rule, not a probabilistic reconstruction.
Export the resulting feature as branch tags:

```bash
toytree anc-state conjunctive -i annotated.nwk --feature habitat \
  | toytree io -x --write-single-feature habitat_anc -o hyphy.nwk
```

The tree includes tags such as `a{forest}`. Mixed or missing states remain
untagged by default, so they are unclassified rather than assigned to an
artificial group. See [conjunctive reconstruction](pcm-asr-conjunctive.md) for
the rule and HyPhy usage.

## Summarize a tree collection

`consensus` reads every tree in a Newick or NEXUS collection. All trees must
have the same unique, nonempty tip names. Here two of three trees share one
split, and the third conflicts:

```bash
printf '%s\n' '((a:1,b:1):2,(c:1,d:1):2);' \
  '((a:2,b:2):3,(c:2,d:2):3);' \
  '((a:1,c:1):2,(b:1,d:1):2);' > trees.nwk
toytree consensus -i trees.nwk -m 0.5 --stats -o consensus.nwk
toytree draw -i consensus.nwk --edge-labels support \
  --edge-labels-format '{:.2f}' -o consensus.svg
```

Support is a fraction of the input trees. The cutoff is inclusive; `-m 1`
requires a split in every tree. The default `-m 0` also considers compatible
minority splits; tied incompatible splits collapse. Inference uses unrooted
splits even when sources are rooted. Branch lengths average only trees
containing the split, with automatic `dist_*` summary features.

Map support onto a supplied topology instead, or export a strict consensus
for another tool:

```bash
head -n 1 trees.nwk > reference.nwk
toytree consensus -i trees.nwk -t reference.nwk -o supported.nwk
cat trees.nwk | toytree consensus -m 1 | toytree io -x -o strict.nwk
```

`--target` cannot be combined with `--min-freq`. Normal mapping unroots the
target when possible while retaining its unrooted lengths. For rooted clade
support and height summaries, supply a rooted target and rooted ultrametric
sources:

```bash
toytree consensus -i trees.nwk -t reference.nwk --ultrametric \
  -o height-summary.nwk
toytree get-data -i height-summary.nwk -f support height_mean height_count -H
```

Height summaries annotate the target; they do not replace its node ages.
Use `-f FEATURE` or `-F EDGE_FEATURE` to request other numeric summaries.
Declared edge ownership routes features entered through `-f` automatically.
Categorical codes and probability vectors cannot be averaged this way.
Missing, nonnumeric, and nonfinite samples are omitted, leaving count zero
and missing summaries when none remain. `--conditional` restricts terminal
edge samples to matching local attachments and requires edge features in
unrooted mapping. See [consensus trees](infer-consensus.md) for the scientific
rules, metadata, and interpretation of the summaries.

`consensus --schema` describes feature and target dependencies. Feature names
must be nonempty; repeated names are handled once. Ownership and interpretation
are checked against the loaded trees. Either the collection or the target may
come from stdin, but both cannot use the same stream. File output is atomic,
including when replacing the source collection or target; retain separate
files when you want to keep both inputs and the resulting summary tree.

## Align tips or fit a time tree

`make-ultrametric` keeps the supplied topology and root. Its default `extend`
method lengthens terminal edges to align tips; this is a geometric transformation,
not an estimate of evolutionary dates. For example:

```bash
toytree make-ultrametric -i tree.nwk --stats -o aligned.nwk
toytree draw -i aligned.nwk -o aligned.svg
toytree make-ultrametric --list
```

Fitted models assume contemporaneous tips. Root the input **before** fitting,
and choose the rate model using the [dating tutorials](make-ultrametric.md).
Here a simple distance tree supplies a reproducible demonstration. A strict
clock fits one rate and fixes the root age to 5:

```bash
printf '%s\n' '((a:1,b:1)AB:1,(c:1,d:1)CD:1)ROOT;' > dating-input.nwk
toytree make-ultrametric -i dating-input.nwk -m clock -c idx:-1=5 \
  --stats -r clock-fit.json -o dated.nwk
toytree draw -i dated.nwk --scale-bar -o dated.svg
toytree io -i dated.nwk -x -o dated-plain.nwk
```

Calibration values establish time units; without calibrations the root age is
fixed to 1 and times are relative. `-c name:AB=1-3 idx:-1=5` combines an age
interval with a fixed root age. Each selector must identify one internal node;
duplicate calibrations and tip calibrations are rejected. Tip sampling times
are not estimated. The root stem is retained but excluded from fitting, so its
stored value must not be interpreted as an estimated duration.

`discrete` requires `-k/--ncat`; penalized models require `-l/--lam`. The following
penalty is illustrative, not automatically selected:

```bash
toytree make-ultrametric -i dating-input.nwk -m discrete -k 2 \
  -c idx:-1=5 --seed 123 -o discrete-time.nwk
toytree make-ultrametric -i dating-input.nwk -m uncorrelated_lognormal -l 0.5 \
  -c idx:-1=5 --seed 123 -r lognormal-fit.json -o lognormal-time.nwk
```

`--report path` saves a versioned JSON record of settings, resolved calibrations,
and public fit diagnostics; the tree stream remains metadata-preserving Newick.
Nonfinite or unavailable diagnostic values are JSON null. A completed fit that
fails convergence or stability checks still saves its requested report, exits
unsuccessfully, and leaves the tree destination unchanged. `--stats` prints a
short summary on stderr; it does not suppress scientific warnings. Inspect
`fit_usable` and `failure_reasons` before interpreting results. Numerical usability
does not establish model adequacy or account for uncertainty in input topology,
branch lengths, or calibrations.

Use `--nstarts`, `-j/--ncores`, and `--seed` for reproducible multistart fitting.
Default starts depend on the model; `--list` describes them. `relaxed` is retained
for compatibility, while `uncorrelated_lognormal` is the recommended uncorrelated
model for new analyses within its documented validation scope. There is no
automatic model, category-count, or penalty selection. `--schema` describes
arguments without loading a tree or fitting code. The former execution-time
`--full` and `--json` modes are replaced by `--stats` and `--report`; `--json` now
only formats `--list` discovery.

## Choose another method

Use `toytree anc-state --help` to select discrete, continuous, regression,
threshold, or conjunctive methods, and `toytree anc-state METHOD --help` for its
inputs and saved outputs. `--schema` describes argument dependencies, output
names, uncertainty and result files without importing fitting code. Omit
model-specific controls when they do not apply: for example, `--bounds-alpha`
requires `--model OU`. Defaults still follow the Python method.
The [ancestral-state overview](pcm-ancestral-state-reconstruction.md)
links to the method tutorials.

For dating workflows, see [aligning tips and fitting time trees](#align-tips-or-fit-a-time-tree).
