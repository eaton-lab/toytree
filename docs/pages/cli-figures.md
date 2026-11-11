<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Drawing and annotating

Use `draw` for direct graphic export, or generate a figure specification when
you want annotation layers and replayable styling. The specification embeds its
tree, feature data, and drawing instructions; it does not depend on the original
tree file remaining in place.

Download [annotated.nwk](cli-assets/annotated.nwk) from the
[data example](cli-data.md) to run this page. For the pie example also download
[ancestral.nwk](cli-assets/ancestral.nwk), produced by the
[analysis workflow](cli-analysis.md#reconstruct-a-categorical-trait).

## Save a drawing

Color tip labels by habitat and label internal edges with support:

```bash
toytree draw -i annotated.nwk -o tree.svg --width 600 --height 360 \
  --tip-labels-colors habitat --tip-labels-colormap Set2 \
  --edge-labels support --edge-labels-format '{:.0f}'
```

The output suffix chooses SVG, PDF, PNG, or HTML; `-f` overrides it. Add `--open`
to open the saved file. Node labels and edge labels are independent. Their masks
select labels and markers without hiding branch paths. For layout, text style,
and feature mappings, use `draw --help` and the [drawing tutorial](drawing-basics.md).

Save graphics and specifications to a separate path from the input tree.
`draw` rejects destinations that would replace it, including symlinks, hardlinks,
and filenames that become identical after applying `-f`'s suffix. Existing output
files are replaced atomically only after the complete export succeeds.

Layout `u` means upward; `un` means unrooted. Circular layouts accept `c` for a
full circle, `c90` for a 90-degree fan, or integer endpoints such as `c350-10`
for a fan crossing zero. Spans must be greater than zero and at most 360 degrees.
Unknown layout names are errors.

```bash
toytree draw -i annotated.nwk --layout c350-10 --tip-labels-align -o fan.svg
```

Label format flags use Python braces, for example `--edge-labels-format '{:.2f}'`.
They require a selected feature. Malformed explicit formats and incompatible
values produce an error identifying the feature and node; they no longer fall
back to raw text. Without a format flag, ordinary string labels remain supported.

## Compose and replay a figure

Add a categorical tile track and a legend. Each `annotate` command accepts
figure JSON and returns updated JSON; `render` exports the graphic:

```bash
toytree draw -i annotated.nwk --spec --width 600 --height 360 \
  | toytree annotate tip-tiles --color-feature habitat --cmap Set2 \
      --depth 18 --offset 36 --id habitats \
  | toytree annotate legend --source habitats --label Habitat \
  | tee habitats.json \
  | toytree render -o habitats.svg
```

[![Eight-tip tree with a habitat tile track and forest/grassland legend](cli-assets/habitats.svg)](cli-assets/habitats.svg)

[Open the habitat figure at full size (SVG).](cli-assets/habitats.svg)

`--id habitats` names a layer; `--source habitats` makes the legend use that
layer's category/color mapping. Color and mark scales also refer to compatible
earlier layers. Annotations are applied in their saved order.

Replay the saved instructions as another graphic format:

```bash
toytree render -i habitats.json -o habitats.pdf
```

`draw --spec` checks drawing features, array lengths, and explicit format values
without creating a canvas, while retaining feature mappings and contextual masks
in the JSON. Annotation commands check instruction syntax without parsing the
embedded tree. Rendering checks the saved instructions and their values again,
then fits the drawing and annotation bounds, including shifted text and tracks. Save JSON to reproduce the data and
instructions; exact graphic bytes can differ across fonts or dependency versions.

## Select nodes and edges

Annotation selectors follow the tree and data commands: use a name, integer
index, `idx:integer`, `name:literal`, or `~regex`. Multiple queries select their
union; overlapping matches are drawn once. `name:001` selects a literal numeric
name, while `idx:-1` selects the root. Duplicate names select all matching nodes.

Highlight the first tip and the root in the example tree:

```bash
toytree draw -i annotated.nwk --spec \
  | toytree annotate node-markers --nodes idx:0 idx:-1 --color red --size 12 \
  | toytree render -o selected.svg
```

Use a literal name to highlight one tip from the downloaded tree:

```bash
toytree draw -i annotated.nwk --spec \
  | toytree annotate tip-markers --nodes name:a --color red --size 10 \
  | toytree render -o selected-tip.svg
```

Tip annotations intersect selections with tips. Edge annotations use child-node
indices to identify branches. Omit selection to retain each method's defaults;
`--show` and `--nodes` are mutually exclusive. Explicit edge-label selection
overrides automatic support deduplication. Use `--show root` to request a root
stem annotation when the drawing includes a stem.

Annotation commands validate instruction syntax and preserve the embedded tree
unchanged. `render` resolves queries, checks feature values and array sizes, and
verifies that source layers supply suitable marks. A name that matches nothing
therefore fails during rendering, with the layer ID in the error message.

Styles use `--style key=value` entries. Hyphenated and underscored spellings name
the same property; duplicate properties and empty values are rejected in flags
and saved specifications. Files are replaced only after serialization succeeds,
retaining existing permissions. Use `-o` for safe replacement; shell `>` redirection
can truncate a destination before a command runs.

## Show ancestral probabilities

The analysis example stores inferred states and ordered posterior vectors in
`ancestral.nwk`. Render those vectors as pies, with their state labels supplying
the legend:

```bash
toytree draw -i ancestral.nwk --spec --width 600 --height 360 \
  | toytree annotate node-pies --data habitat_anc_posterior \
      --size 18 --cmap Set2 --id states \
  | toytree annotate legend --source states --label "Ancestral habitat" \
  | tee ancestral.json \
  | toytree render -o ancestral.svg
```

[![Ancestral habitat probabilities drawn as node pies with an ordered state legend](cli-assets/ancestral.svg)](cli-assets/ancestral.svg)

[Open the ancestral-probability figure at full size (SVG).](cli-assets/ancestral.svg)

Pie components follow the feature's declared state order. `edge-pies` places
supplied vectors at branch midpoints; changing placement does not estimate
branch histories. Selection defaults belong to each method. Use `--show internal`
for internal nodes excluding the root, or `--nodes` for explicit queries.
See [node pies](anno-add-node-pie-markers.md) and
[edge pies](anno-add-edge-pie-markers.md) for probability data and placement.

## Intervals and tip paths

For node-age intervals, download [intervals.tsv](cli-assets/intervals.tsv).
It contains illustrative lower/upper heights for every node: tips are fixed at
zero, and internal nodes of this exact tree are identified by index. Load it before creating the specification:

```bash
toytree load-data -i annotated.nwk --table intervals.tsv \
  | toytree draw --spec --width 600 --height 360 --scale-bar \
  | toytree annotate node-bars --bar-min age_lower --bar-max age_upper \
      --size 0.3 --color steelblue --opacity 0.5 \
  | toytree render -o intervals.svg
```

Bounds are **absolute node heights in tree units**, not lengths relative to each
node or generic trait confidence intervals. The supplied intervals illustrate
placement; they were not estimated by the CTMC. Read [node bars](anno-add-node-bars.md)
for units and supported layouts.

Tip paths extend selected tips toward aligned tracks or chosen endpoints:

```bash
toytree draw -i annotated.nwk --spec --width 600 --height 360 \
  | toytree annotate tip-paths --depth 70 --bezier-fractions 0.2 0.8 \
      --color-feature habitat --cmap Set2 \
  | toytree render -o paths.svg
```

`--depth` is a pixel extension; feature-based spans and ends use tree coordinates.
Tip paths require a linear layout. See [tip paths](anno-add-tip-paths.md) for
alignment and curvature examples.

Discover other layers with `toytree annotate --help`; each method has its own
help and examples. The [annotation tutorials](annotate-intro.md) explain labels,
markers, bars, tiles, scales, and styling without repeating them in this guide.
