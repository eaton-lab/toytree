<div class="nb-md-page-hook" aria-hidden="true"></div>

# Tabular data and pandas

Trait observations often arrive as a table with one row per species and one column per measurement. Read that table with pandas, then attach its columns to a tree with `set_node_data_from_dataframe`. Toytree can retain declared categories and feature metadata so that state identities remain consistent when data are transferred, plotted, or analyzed.

This page follows a small habitat and body-mass dataset. [Tree parsing](parse_trees.md) covers loading the tree itself; [Data/Features](core-data.md) explains node attributes and single-feature updates.


```python
from io import StringIO

import pandas as pd
import toytree
```

## Read and inspect a table

For a file, use `pd.read_csv("traits.csv")`, or `pd.read_csv("traits.tsv", sep="\t")` for tab-separated data. Here a short CSV string keeps the example self-contained. Specify a string dtype for identifiers that must retain leading zeros. Pandas also provides options for delimiters and missing-value markers; see [`read_csv`](https://pandas.pydata.org/docs/reference/api/pandas.read_csv.html).


```python
tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")

csv_text = """species,habitat,mass_g
a,dry,12.5
b,wet,18.2
c,dry,
d,,15.0
"""
table = pd.read_csv(StringIO(csv_text), dtype={"species": "string"})
```


```python
table
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>species</th>
      <th>habitat</th>
      <th>mass_g</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>a</td>
      <td>dry</td>
      <td>12.5</td>
    </tr>
    <tr>
      <th>1</th>
      <td>b</td>
      <td>wet</td>
      <td>18.2</td>
    </tr>
    <tr>
      <th>2</th>
      <td>c</td>
      <td>dry</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>3</th>
      <td>d</td>
      <td>NaN</td>
      <td>15.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
table.dtypes
```




    species    string[python]
    habitat            object
    mass_g            float64
    dtype: object



### Match rows to tips

Use species names to match rows independently of their order. This dataset has one observation per tip, so check for missing or duplicate identifiers and names absent from the tree before importing. The comparison below also reports tips without rows; those may be intentional in an incomplete dataset.


```python
if table["species"].isna().any() or table["species"].duplicated().any():
    raise ValueError("Each row needs a unique species name.")

tips = set(tree.get_tip_labels())
unknown = set(table["species"]) - tips
if unknown:
    raise ValueError(f"Species absent from the tree: {sorted(unknown)}")

print("Tips without rows:", sorted(tips - set(table["species"])))
```

    Tips without rows: []


## Declare categorical states

Declare the possible habitat states before importing the table. Including `"intermediate"` retains this state even though no sampled tip has that value. Check observations first: conversion to a restricted pandas categorical type can turn an unexpected label into a missing value. See [pandas categorical data](https://pandas.pydata.org/docs/user_guide/categorical.html).


```python
habitat_type = pd.CategoricalDtype(
    categories=["dry", "intermediate", "wet"],
)
unexpected = set(table["habitat"].dropna()) - set(habitat_type.categories)
if unexpected:
    raise ValueError(f"Unknown habitat labels: {sorted(unexpected)}")

table["habitat"] = table["habitat"].astype(habitat_type)
```

Toytree records these categories as `state_labels` and sets `type="categorical"`. It preserves the declared order and unused categories. That order identifies states for compatible analyses and drawings; pandas `ordered=True` does not select an ordinal evolutionary model.

Supported state labels are all strings or all integers, excluding Booleans. Floating-point, datetime, mixed-type, and Boolean category labels are rejected. Such values can still be stored as ordinary feature data without categorical declarations.

## Attach columns to the tree

Set `query_column="species"` explicitly. Each remaining column becomes a feature. The habitat column supplies its categorical metadata automatically; mass units are supplied separately under `notes`. Units recorded in notes do not convert values or change calculations.


```python
annotated = tree.set_node_data_from_dataframe(
    table,
    query_column="species",
    metadata={"mass_g": {"notes": {"units": "g"}}},
)
```


```python
annotated.get_tip_data(["habitat", "mass_g"], names=True)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>habitat</th>
      <th>mass_g</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>a</th>
      <td>dry</td>
      <td>12.5</td>
    </tr>
    <tr>
      <th>b</th>
      <td>wet</td>
      <td>18.2</td>
    </tr>
    <tr>
      <th>c</th>
      <td>dry</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>d</th>
      <td>NaN</td>
      <td>15.0</td>
    </tr>
  </tbody>
</table>
</div>




```python
annotated.feature_metadata
```




    {'habitat': {'state_labels': ('dry', 'intermediate', 'wet'),
      'type': 'categorical'},
     'mass_g': {'notes': {'units': 'g'}}}



The method returns a modified copy by default and leaves the input table unchanged. Use `inplace=True` to update the input tree; every column is validated before that update.

Missing queries or values are skipped for each imported feature. Nodes without an assignment receive `NaN`, including internal nodes and nodes with previous values for that feature. For a partial update that preserves other nodes' values, use `set_node_data` with a mapping and its default `default=None`.

### Select the index or one column

A table indexed by species names can use `query_column="index"`. Integer queries refer to node indices, which can change after topology edits; names are usually preferable when transferring tip traits between trees. Node names and regular expressions follow the [node query rules](core-query.md).


```python
indexed = table.set_index("species")
from_index = tree.set_node_data_from_dataframe(
    indexed,
    query_column="index",
    metadata={"mass_g": {"notes": {"units": "g"}}},
)

# A Series also uses its index to select nodes.
from_series = tree.set_node_data("habitat", indexed["habitat"])
```

If `query_column` is omitted, a non-RangeIndex supplies queries. With a RangeIndex, Toytree uses the first column when its name is `query`, `idx`, or `name` (case-insensitive), or when `table_headers` is supplied; otherwise it uses the index. Explicit selection makes the import easier to read.

### Integer-coded states

Integer values alone do not distinguish counts from state codes. Declare categories when integers identify discrete states. Here state `2` is retained although it is unobserved.


```python
coded = pd.Series(
    pd.Categorical([0, 1, 0, None], categories=[0, 1, 2]),
    index=tree.get_tip_labels(),
    name="habitat_code",
)
coded_tree = tree.set_node_data("habitat_code", coded)
```


```python
coded_tree.feature_metadata
```




    {'habitat_code': {'state_labels': (0, 1, 2), 'type': 'categorical'}}



## What metadata means

Toytree infers categorical metadata from a declared categorical dtype. Plain strings, numbers, Booleans, and vectors acquire no semantic tags. For example, two numbers in a cell do not establish whether they are probabilities, a range, or two measurements.

| Tag | Effect |
| --- | --- |
| `state_labels` | Declares state identities and their order; setters check categorical values against them. |
| `type` | Selects categorical-value or probability-row validation. |
| `association` | Declares node or edge ownership; edge values follow their edges during rerooting. |
| `notes` | Stores descriptions, units, or provenance for readers. It does not affect calculations. |

Unknown top-level tags raise an error. See [feature metadata](core-data.md#feature-metadata) for the shared contract.

### Node and edge ownership

Custom features belong to nodes unless declared as edge data or parsed from edge metadata in a tree file. Neither a numeric dtype nor a column name such as `rate` establishes edge ownership. Use `metadata={"association": "edge"}` for a single feature, or a per-feature entry for a DataFrame. The single-feature setter also accepts `edge=True`. See [rooting and branch data](mod-rooting-data.md) for how ownership affects rerooting.

### Probability rows

Supply both the state labels and `type="probabilities"`. Each nonmissing row must have one finite, nonnegative value per state and sum to one. The tuple order is the declared label order. These illustrative rows show the storage format, not fitted ancestral probabilities.


```python
probabilities = pd.DataFrame(
    {"habitat_p": [(0.8, 0.1, 0.1), (0.1, 0.2, 0.7)]},
    index=["a", "b"],
)
with_probabilities = annotated.set_node_data_from_dataframe(
    probabilities,
    query_column="index",
    metadata={
        "habitat_p": {
            "state_labels": ("dry", "intermediate", "wet"),
            "type": "probabilities",
        },
    },
)
```


```python
with_probabilities.get_tip_data("habitat_p", names=True)
```




    a    (0.8, 0.1, 0.1)
    b    (0.1, 0.2, 0.7)
    c                NaN
    d                NaN
    Name: habitat_p, dtype: object



## Transfer metadata with pandas

Getters copy feature metadata into the returned pandas object's attributes: a Series uses `attrs["metadata"]`; a DataFrame uses `attrs["feature_metadata"]`, keyed by feature name. These are independent copies. The getters let pandas determine output dtypes from the values, so a categorical feature need not return a categorical dtype, and missing values may cause integer values to appear as floats.


```python
traits = annotated.get_tip_data(["habitat", "mass_g"], names=True)
habitat = annotated.get_tip_data("habitat", names=True)
```


```python
traits.attrs
```




    {'feature_metadata': {'habitat': {'state_labels': ('dry',
        'intermediate',
        'wet'),
       'type': 'categorical'},
      'mass_g': {'notes': {'units': 'g'}}}}




```python
# Transfer both features and their metadata to a tree with the same tip names.
transferred = tree.set_node_data_from_dataframe(traits, query_column="index")
transferred_series = tree.set_node_data("habitat", habitat)
```

Pandas operations may discard or alter `.attrs`; inspect them after combining or transforming tables. See [pandas attributes](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.attrs.html). If you need categorical operations in pandas again, reconstruct the dtype from the stored labels.


```python
habitat_dtype = pd.CategoricalDtype(
    categories=habitat.attrs["metadata"]["state_labels"],
)
habitat = habitat.astype(habitat_dtype)
```

### Overrides and renamed columns

For each feature, Toytree uses the first available declaration: explicit `metadata`, carried pandas metadata, categorical dtype, then metadata already on the tree. A Series's own `attrs["metadata"]` takes precedence over its inherited `attrs["feature_metadata"]` entry.

Explicit dictionaries replace interpretation and notes rather than merging them. An empty dictionary clears those fields and suppresses categorical inference for that import. Both preserve existing node/edge ownership unless `association` is explicitly changed. When adding notes to a categorical feature, include its state declaration too.

Use `table_headers` to rename features during import. Carried metadata follows the original columns; explicit metadata uses the destination names.


```python
# Keep the inferred habitat declaration and add provenance.
habitat_metadata = annotated.feature_metadata["habitat"]
habitat_metadata["notes"] = {"source": "example observations"}

renamed = tree.set_node_data_from_dataframe(
    traits,
    query_column="index",
    table_headers=["environment", "body_mass"],
    metadata={"environment": habitat_metadata},
)
```


```python
renamed.feature_metadata
```




    {'environment': {'state_labels': ('dry', 'intermediate', 'wet'),
      'type': 'categorical',
      'notes': {'source': 'example observations'}},
     'body_mass': {'notes': {'units': 'g'}}}



## Save values and their interpretation

CSV/TSV files store table values but do not retain `.attrs` or categorical declarations. After reading them again, reapply the categories and metadata. Keep state labels separate from the observed unique values so an absent state is not lost.

To preserve selected features and their metadata together with the tree, use `include_metadata=True`. The resulting text contains a Toytree schema comment that restores categorical identities, probability labels, and ownership when parsed by Toytree.


```python
text = annotated.write(
    features=["habitat", "mass_g"], include_metadata=True,
)
restored = toytree.tree(text)
```


```python
restored.feature_metadata == annotated.feature_metadata
```




    True



Use `path="traits.nwk"` in that call to write a file. Metadata notes in this text format must use supported JSON values; arbitrary Python objects require native serialization. Other programs may ignore Toytree's schema comment. See [writing tree data](write_trees.md) and [metadata persistence](core-data.md#ownership-and-descriptive-notes) for storage guidance.

## Validation

Regression tests cover categorical declarations through Series and DataFrame imports, unused categories, missing values, override precedence, renamed columns, and unchanged input objects. They also check metadata transfer through pandas getters, text and native serialization, and rejection of invalid declarations before an in-place update. See the [pandas metadata tests](https://github.com/eaton-lab/toytree/blob/master/tests/core/test_pandas_metadata.py) and [feature metadata tests](https://github.com/eaton-lab/toytree/blob/master/tests/core/test_feature_metadata.py). These checks verify data handling; declaring metadata does not establish that a scientific model is appropriate.

## Importing tables with the CLI

For a shell workflow, import the table and declare each feature's interpretation
in subsequent commands:

```bash
toytree load-data -i tree.nwk --table traits.csv \
    --separator ',' --query-column species \
  | toytree set-data -f habitat \
      --state-labels dry intermediate wet --type categorical \
  | toytree set-data -f mass_g --note units=g \
  > annotated.nwk
toytree get-data -i annotated.nwk --metadata
```

CLI table imports update listed nodes and preserve unlisted values; `--replace`
requests full-column replacement. Python table loading and DataFrame setters
use the same update default. Empty CLI cells are explicit
nulls. Literal `NA` and leading-zero identifiers remain text; use `--column-dtype`
and `--missing` for explicit conversion rules.

Use `get-data --json` and `load-data --from-json` to transfer exact
values and metadata together on a tree with matching ordered topology and
names. Ordinary CSV/TSV cannot carry these metadata declarations. See the
[CLI guide](cli-data.md#inspect-values-and-metadata) for inspection and export examples.


## Shared data loading and metadata inspection

The CLI commands are `load-data`, `set-data`, and `get-data`. Python's
`load_data` returns a tree copy; use `inplace=True` for a validated inplace edit.
DataFrame setters now update listed nodes by default (`replace=True` fills
unlisted nodes with NaN), and missing cells are explicit assignments.

Declare categorical interpretation to infer sorted observed states when no
state declaration exists. Specify labels explicitly to retain unused states or
scientific ordering. Probability vectors always require declared component
identities. Metadata update mode preserves fields and merges notes by key;
replacement remains the Python default.

Use `dtype` for value representation and `type` for scientific interpretation.
Python setters accept already typed values and declarations such as
`metadata={"type": "categorical"}`. `load_data(column_dtypes=...)` controls
text parsing, while `get_node_data(dtype=...)` controls pandas output.
The metadata view lists observed representations in `dtype` (possibly
mixed) and interpretation in `type`, without coercing the stored values.



```python
import io
```


```python
observed = toytree.tree("((a:1,b:1):1,c:2);")
traits = io.StringIO("name\thabitat\tsample_id\na\tforest\t001\nb\tgrassland\t002\n")
```


```python
observed = observed.load_data(traits, format="table")
```


```python
observed = observed.set_node_data(
    "habitat", metadata={"type": "categorical"}, metadata_mode="update",
)
```


```python
observed = observed.set_node_data(
    "habitat", metadata={"notes": {"source": "field survey"}}, metadata_mode="update",
)
```


```python
observed.get_node_data("habitat", view="metadata")
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>association</th>
      <th>dtype</th>
      <th>type</th>
      <th>state_labels</th>
      <th>present</th>
      <th>missing</th>
      <th>absent</th>
      <th>notes</th>
    </tr>
    <tr>
      <th>feature</th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
      <th></th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>habitat</th>
      <td>node</td>
      <td>str</td>
      <td>categorical</td>
      <td>(forest, grassland)</td>
      <td>2</td>
      <td>0</td>
      <td>3</td>
      <td>{'source': 'field survey'}</td>
    </tr>
  </tbody>
</table>
</div>




```python
observed.get_node_data(["habitat", "sample_id"], nodes=[0, 1], dtype=object)
```




<div>
<style scoped>
    .dataframe tbody tr th:only-of-type {
        vertical-align: middle;
    }

    .dataframe tbody tr th {
        vertical-align: top;
    }

    .dataframe thead th {
        text-align: right;
    }
</style>
<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>habitat</th>
      <th>sample_id</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>forest</td>
      <td>001</td>
    </tr>
    <tr>
      <th>1</th>
      <td>grassland</td>
      <td>002</td>
    </tr>
  </tbody>
</table>
</div>
