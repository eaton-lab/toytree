<div class="nb-md-page-hook" aria-hidden="true"></div>
<div class="cli-guide" hidden></div>

# Loading and inspecting data

A tree with well-described traits can pass directly to reconstruction or drawing.
The usual workflow is to load values, declare their interpretation, and inspect
the result. `load-data` reads tables or generated JSON, `set-data` edits one
feature, and `get-data` returns values or metadata.

## Example inputs

Download [tree.nwk](cli-assets/tree.nwk) and [traits.tsv](cli-assets/traits.tsv)
into the same working directory. The tree has eight named tips and internal
support labels:

```text
(((a:1,b:1)95:1,(c:1,d:1)90:1)85:1,((e:1,f:1)80:1,(g:1,h:1)99:1)88:1)100:0;
```

The tab-separated table contains measured mass, literal sample identifiers,
categorical habitat, and illustrative observation probabilities. Its first
column identifies nodes by name; the probability components are **forest, then
grassland**.

| name | mass | sample_id | habitat | habitat_probs |
|---|---:|---|---|---|
| a | 1.5 | 001 | forest | [0.9, 0.1] |
| b | 1.8 | 002 | forest | [0.8, 0.2] |
| c | 2.1 | 003 | forest | [0.7, 0.3] |
| d | 2.4 | 004 | grassland | [0.3, 0.7] |
| e | 3.2 | 005 | grassland | [0.1, 0.9] |
| f | 3.5 | 006 | grassland | [0.2, 0.8] |
| g | 2.8 | 007 | forest | [0.6, 0.4] |
| h | 4.0 | 008 | grassland | [0.1, 0.9] |

## Load values and declare interpretation

Choose value representations explicitly, then attach scientific interpretation:

```bash
toytree load-data -i tree.nwk --table traits.tsv \
    --column-dtype mass=float --column-dtype sample_id=str \
    --column-dtype habitat=str --column-dtype habitat_probs=json \
  | toytree set-data -f habitat --type categorical \
      --state-labels forest grassland \
  | toytree set-data -f habitat_probs --type probabilities \
      --state-labels forest grassland \
  > annotated.nwk
```

`dtype` controls how text becomes values: `001` stays a string, mass becomes a
float, and JSON arrays become vectors. `type` describes interpretation:
`categorical` declares states, and `probabilities` declares vectors in the supplied
state order. Ordinary numeric features such as mass need no interpretation type.
Categorical labels can be inferred if omitted; probability order must be declared
and must match the data.

The resulting [annotated.nwk](cli-assets/annotated.nwk) is also available to
start later guides directly. Table imports update matched rows and preserve
untouched values. Empty cells become null by default. Use `--replace` only when
you intend to replace whole columns, or `--separator ','` for CSV input.
Missing tokens supplied with `--missing` replace the empty-cell default; literal
`NA` and leading-zero identifiers remain strings under conservative inference.
Table options require `--table`, including when explicitly set to their defaults.
Use `--from-json` alone for records exported by `get-data`.

## Inspect values and metadata

```bash
toytree get-data -i annotated.nwk -f sample_id mass habitat -n a b -H
toytree get-data -i annotated.nwk -f habitat habitat_probs --metadata
```

The first command shows two selected rows. Metadata inspection reports ownership,
observed `dtype`, interpretation `type`, ordered states, and present/missing/absent
counts. `dtype` may list multiple representations for mixed data. The long view
expands each probability vector into ordered state rows:

```bash
toytree get-data -i annotated.nwk -f habitat_probs -n a --long -H
```

<!-- cli-output: probability-rows -->
```output
idx name       feature     state probability
  0    a habitat_probs    forest         0.9
  0    a habitat_probs grassland         0.1
```

Selection remains in node-index order. Use `idx:0` for an index, `name:001` for
a numeric-looking name, or a quoted `~regular-expression`. Bare integers select
indices. Add `--tips-only` to intersect the selection with tips. Omit `--nodes`
or `--features` to select all. Each flag requires at least one value when used.
A valid internal-node selection combined with `--tips-only` returns zero rows;
metadata still shows the feature declarations, with zero coverage counts.

Format a readable export without changing the stored values:

```bash
toytree get-data -i annotated.nwk -f sample_id mass -t -F %.3f \
  -s ',' -o measurements.csv
```

`--float-format` accepts a single floating conversion such as `%.3f`, `%.6g`,
or `%.2e`. It affects floating-point cells only, leaving integers and containers
unchanged. Delimited output uses one separator character. `-H` and metadata text
override the separator; `--json` ignores all presentation options. `--index-by-name`
is a display option and permits duplicate names; use JSON for lossless transfer.

## Edit one feature

Metadata-only edits retain existing values. This adds a source note and saves a
new tree; inspect one feature to see all its notes and states:

```bash
toytree set-data -i annotated.nwk -f habitat --note source=field-survey \
  -o noted.nwk
toytree get-data -i noted.nwk -f habitat --metadata
```

For a manual correction, use `--set a=forest`; add `--dtype str` when the value
representation should be explicit. `--association edge` declares a branch
feature. Metadata is validated against retained values as well as new ones.
For metadata-only edits, omit `--set`; an explicitly empty assignment flag is
an error. `--dtype` requires values, and `--inherit` requires assignments.
`--clear-metadata` retains ownership while clearing interpretation and notes;
use `--remove-note` instead when removing individual notes.

Check an edit or import, including metadata and portable serialization, without
writing a tree:

```bash
toytree set-data -i annotated.nwk -f habitat --set name:a=forest \
  --dtype str --validate-only
toytree load-data -i annotated.nwk --table traits.tsv \
  --column-dtype habitat_probs=json --validate-only
```

Malformed instructions and detectable output-path errors fail before reading
input. Query matches, imported column names, and retained values are checked
once the required data is available. `--validate-only` cannot be combined with
`-o`. Use `-o` for atomic file replacement, including safe same-path edits;
shell redirection can truncate an existing file before the command starts.

## Export and reload feature records

Use tables for readable values; use generated JSON when transferring values and
metadata without losing types, missingness, or sparse attributes:

```bash
toytree get-data -i annotated.nwk -f sample_id mass habitat habitat_probs \
  --json -o data.json
toytree load-data -i tree.nwk --from-json data.json -o restored.nwk
```

The JSON records node indices with ordered topology and names, so the receiving
tree must match. Duplicate names do not collapse rows. `--metadata --json`
exports interpretation alone. Feature JSON is distinct from the figure JSON
used by `draw --spec`.

Continue with [analyses](cli-analysis.md) or [figures](cli-figures.md). For Python
loading and metadata APIs, see [node data](core-data.md) and
[data and pandas](data-pandas.md).
