<div class="nb-md-page-hook" aria-hidden="true"></div>

# Data/Features

By assigning data to nodes in a ``ToyTree`` you can enable many new approaches for data visualization and statistical analyses.

This section focuses on recommended workflows for assigning data to a tree and fetching the data back in tabular format. We recommend using `ToyTree` objects themselves as the primary data storage object.

For CSV/TSV trait tables, categorical types, and metadata transfer, see [Tabular data and pandas](data-pandas.md).



```python
import toytree

```


```python
# an example tree
tree = toytree.rtree.unittree(ntips=5, seed=123)

```

## Simple Example
The methods `set_node_data` and `get_node_data` are broadly useful for assigning data to nodes and fetching data from nodes.

The setter method returns a ``ToyTree`` in which ``data`` is assigned to nodes in the tree by matching node queries, such as names, idx labels, or regular expressions.


```python
# dict mapping node queries to values
data = {0: 'a', 1: 'b', 2: 'c', 3: 'd', 4: 'e', 5: 'f', 6: 'g', 7: 'h', 8: 'i'}

# store tree with feature "X" set on Nodes 0,1,2
tree = tree.set_node_data(feature="X", data=data)
```


```python
# get the values of "X" for all Nodes in idx traversal order
tree.get_node_data("X")
```




    0    a
    1    b
    2    c
    3    d
    4    e
    5    f
    6    g
    7    h
    8    i
    Name: X, dtype: object



By returning a ``ToyTree`` you can easily chain the setter method with other tree-based methods to set data to a tree and then subsequently perform steps such as drawing a tree that displays those data, or fetching the data for other analyses. Below we chain the 'set' and 'get' methods in one call.


```python
# chain the two functions together to set & get values for a feature
tree.set_node_data("X", data=data).get_node_data("X")
```




    0    a
    1    b
    2    c
    3    d
    4    e
    5    f
    6    g
    7    h
    8    i
    Name: X, dtype: object



## Features
In `toytree` terminology a "feature" is a named trait stored to one or more nodes in a tree. Each `ToyTree` object has several data features by default: ``idx``, ``name``, ``height``, ``dist``, and ``support``.

You can create and store additional features under almost any name (except for a few disallowed names and characters). When you load a tree from a newick, NHX, or NEXUS formatted data file it will often contain additional metadata that are stored as features. Several examples are shown in the [tree parsing documentation](parse_trees.md).

A `ToyTree` contains a dynamic property `.features` that lists all features currently assigned one or more Nodes in the tree.


```python
# all feature names assigned to at least one Node in this tree
tree.features
```




    ('idx', 'name', 'height', 'dist', 'support', 'X')



### Data as Node attributes

Data stored to a ``ToyTree`` is actually stored to its underlying `Node` objects as [Node attributes](core-node.md#attributes).

This is demonstrated below where data is assigned to a feature named "Z" for two Nodes in the tree. Setting and retrieving data directly from Nodes as attributes like this is allowed. However, for general `toytree` usage, we recommend using the helper functions `set_node_data` and `get_node_data` to set and retrieve data as they provide a number of benefits, especially in terms of dealing with missing values, checking data types, and ordering data values.


```python
# set a value for the attribute (feature) named "Z" on two Nodes
tree[0].Z = "A"
tree[1].Z = "B"
```

When the `get_node_data` function is called without any features selected it returns a dataframe showing all features on the current tree. Here, this tree includes the five default features in addition to the new feature "X" for which we assigned a str value to several Nodes above, and it also includes the attribute "Z", for which we manually assigned values to two Nodes. For other Nodes that do not contain a "Z" feature a default missing value of NaN (math.nan) is returned in the dataframe.


```python
# return a dataframe with all feature data
tree.get_node_data()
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
      <th>idx</th>
      <th>name</th>
      <th>height</th>
      <th>dist</th>
      <th>support</th>
      <th>X</th>
      <th>Z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>r0</td>
      <td>0.00</td>
      <td>0.75</td>
      <td>NaN</td>
      <td>a</td>
      <td>A</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>r1</td>
      <td>0.00</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>b</td>
      <td>B</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>r2</td>
      <td>0.00</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>c</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>r3</td>
      <td>0.00</td>
      <td>0.50</td>
      <td>NaN</td>
      <td>d</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>r4</td>
      <td>0.00</td>
      <td>1.00</td>
      <td>NaN</td>
      <td>e</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td></td>
      <td>0.25</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>f</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td></td>
      <td>0.50</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>g</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td></td>
      <td>0.75</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>h</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td></td>
      <td>1.00</td>
      <td>0.00</td>
      <td>NaN</td>
      <td>i</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



## Set Node data
The `set_node_data` method is used to assign data for one feature at a time.

Data can be entered as a mapping (e.g., dictionary) or sequence of values (e.g., list). A number of options are available to make it easier to assign values to many nodes without having to type each name individually.

A related function is also available, `set_node_data_from_dataframe`, which allows setting multiple features at the same time from tabular data loaded as a pandas DataFrame. Here, however, we will focus on adding single features at a time.

### data: mapping

Enter data as a mapping (e.g., ``dict``) where the keys are valid [Node Queries](core-query.md), such as a node name, idx label, or regular expression.

You do not have to assign a value to every node in a tree. You can enter ``data`` as a dict selecting only a subset of Nodes and all others will not have their feature value assigned or modified.


```python
# a mapping of node idx labels to values
data = {0: 10, 1: 10, 2: 10, 3: 20, 8: 50}

# set data to feature "Y" for a set of Nodes
tree = tree.set_node_data("Y", data=data)
tree.get_node_data("Y")
```




    0    10.0
    1    10.0
    2    10.0
    3    20.0
    4     NaN
    5     NaN
    6     NaN
    7     NaN
    8    50.0
    Name: Y, dtype: float64



In this example the data dictionary selects nodes using a variety of Node Queries. The first is a regular expression that matches the first four nodes in the tree, the second matches the node named "r4", and the last matches the node with int index of 8.


```python
# a mapping with different types of supported node query keys
data = {"~r[0-3]": 10, "r4": 20, 8: 50}

# set data to feature "Y"
tree = tree.set_node_data(feature="Y", data=data)
tree.get_node_data("Y")
```




    0    10.0
    1    10.0
    2    10.0
    3    10.0
    4    20.0
    5     NaN
    6     NaN
    7     NaN
    8    50.0
    Name: Y, dtype: float64



### data: sequence
You can alternatively set data to all Nodes in a tree by entering the values as a sequence (e.g., list, ndarray) in Node idx order. Note that this requires you to have already properly ordered your input data and to be aware of the Node idx order of your current tree. Thus, this method is more error prone than assigning data by dictionary. Nevertheless, the option is available.

A ``ToyTreeError`` will be raised if you try to set data to a tree using a sequence that is not ``nnodes`` in length. In that case, you must use a ``mapping`` based input such as a dict to specify the assignment.


```python
# get a list of feature vlaues in idx order
data = tree.get_node_data("Y").tolist()

# set data as a sequence of length nnodes in idx order
tree = tree.set_node_data(feature="Y", data=data)
tree.get_node_data("Y")
```




    0    10.0
    1    10.0
    2    10.0
    3    10.0
    4    20.0
    5     NaN
    6     NaN
    7     NaN
    8    50.0
    Name: Y, dtype: float64



### inplace
Use ``inplace=True`` to store data directly to the input tree rather than returning a copy on which the data has been assigned.


```python
# set data w/ inplace=False returns a copy of the tree with data assigned
tree.set_node_data(feature="Y", data=data, inplace=True)

# set data w/ inplace=True returns the tree with data assigned
tree.set_node_data(feature="Y", data=data, inplace=True);
```

### default
Use the `default` arg to set a value to all other nodes that do not have assignments in ``data``.


```python
# set data to feature "Y" using a dict w/ node queries, and the default arg
data = {"~r[0-3]": 10, "r4": 20, 8: 50}
tree.set_node_data(feature="Y", data=data, inplace=True, default=0)
tree.get_node_data("Y")
```




    0    10
    1    10
    2    10
    3    10
    4    20
    5     0
    6     0
    7     0
    8    50
    Name: Y, dtype: int64



Use ``default=float('nan')`` to "clear" the data for a Node that is not listed in ``data``, it will not be overwritten by ``default=None``.

See Also [NaN data](#nan-data).



```python
# set new data to feature "Y" and overwrite previous data at unspecified nodes to NaN
data = {"~r[0-3]": 10, "r4": 20, 8: 50}
tree.set_node_data(feature="Y", data=data, inplace=True, default=float('nan'))
tree.get_node_data("Y")
```




    0    10.0
    1    10.0
    2    10.0
    3    10.0
    4    20.0
    5     NaN
    6     NaN
    7     NaN
    8    50.0
    Name: Y, dtype: float64



### inherit

``inherit`` can be used to assign a value to a node and all of its descendants.

You can assign values only to the parent node of a clade and use ``inherit=True`` to assign the value to that node and all its descendants. Values are assigned in postorder traversal (roots to tips) so you can enter nested parent node keys.


```python
# set data to feature "Y" for a clade using inherit=True
tree.set_node_data("Y", data={6: 100.0}, inplace=True, inherit=True)
tree.get_node_data("Y")
```




    0     10.0
    1    100.0
    2    100.0
    3    100.0
    4     20.0
    5    100.0
    6    100.0
    7      NaN
    8     50.0
    Name: Y, dtype: float64



## Get Node data

``get_node_data`` extracts feature data from a tree in the correct idx order for plotting.

Data are returned for a single feature as a pandas ``Series``, or for multiple features as a pandas ``DataFrame``.

When a feature has not been assigned to all Nodes in a tree ``nan`` will be returned for missing values, but this can be changed by setting a value for the ``missing`` arg.

### Get a single feature
By entering the name of a feature in the tree a pandas Series will be returned with all of the Node values for that feature. Here the Series index contains Node idx labels representing the Nodes in an idxorder traversal of the tree.


```python
# return values for feature "dist"
tree.get_node_data(feature="dist")
```




    0    0.75
    1    0.25
    2    0.25
    3    0.50
    4    1.00
    5    0.25
    6    0.25
    7    0.25
    8    0.00
    Name: dist, dtype: float64




```python
# return values for feature 'Z' which has data for only 2 Nodes
tree.get_node_data("Z")
```




    0      A
    1      B
    2    NaN
    3    NaN
    4    NaN
    5    NaN
    6    NaN
    7    NaN
    8    NaN
    Name: Z, dtype: object




```python
# return values for feature 'Z' with an imputed missing value
tree.get_node_data("Z", missing="C")
```




    0    A
    1    B
    2    C
    3    C
    4    C
    5    C
    6    C
    7    C
    8    C
    Name: Z, dtype: object



The pandas Series object is convenient for viewing and can be easily converted to other object types, like below.


```python
# convert a single trait Series to a dict
tree.get_node_data("Z", missing="C").to_dict()
```




    {0: 'A', 1: 'B', 2: 'C', 3: 'C', 4: 'C', 5: 'C', 6: 'C', 7: 'C', 8: 'C'}




```python
# convert a single trait Series to a numpy ndarray
tree.get_node_data("Z", missing="C").values
```




    array(['A', 'B', 'C', 'C', 'C', 'C', 'C', 'C', 'C'], dtype=object)



### Get multiple features
By default ``get_node_data`` returns a DataFrame with all features in a tree.



```python
# return Node values for all features
tree.get_node_data()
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
      <th>idx</th>
      <th>name</th>
      <th>height</th>
      <th>dist</th>
      <th>support</th>
      <th>X</th>
      <th>Y</th>
      <th>Z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>0</td>
      <td>r0</td>
      <td>0.00</td>
      <td>0.75</td>
      <td>NaN</td>
      <td>a</td>
      <td>10.0</td>
      <td>A</td>
    </tr>
    <tr>
      <th>1</th>
      <td>1</td>
      <td>r1</td>
      <td>0.00</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>b</td>
      <td>100.0</td>
      <td>B</td>
    </tr>
    <tr>
      <th>2</th>
      <td>2</td>
      <td>r2</td>
      <td>0.00</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>c</td>
      <td>100.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>3</th>
      <td>3</td>
      <td>r3</td>
      <td>0.00</td>
      <td>0.50</td>
      <td>NaN</td>
      <td>d</td>
      <td>100.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>4</th>
      <td>4</td>
      <td>r4</td>
      <td>0.00</td>
      <td>1.00</td>
      <td>NaN</td>
      <td>e</td>
      <td>20.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>5</th>
      <td>5</td>
      <td></td>
      <td>0.25</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>f</td>
      <td>100.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>6</th>
      <td>6</td>
      <td></td>
      <td>0.50</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>g</td>
      <td>100.0</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>7</th>
      <td>7</td>
      <td></td>
      <td>0.75</td>
      <td>0.25</td>
      <td>NaN</td>
      <td>h</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>8</th>
      <td>8</td>
      <td></td>
      <td>1.00</td>
      <td>0.00</td>
      <td>NaN</td>
      <td>i</td>
      <td>50.0</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



You can enter a sequence of feature names and of imputed missing values to construct a table for only a subset of features.


```python
# return values for two features, with different imputed missing values
tree.get_node_data(["support", "Z"], missing=[100, "C"])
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
      <th>support</th>
      <th>Z</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>100</td>
      <td>A</td>
    </tr>
    <tr>
      <th>1</th>
      <td>100</td>
      <td>B</td>
    </tr>
    <tr>
      <th>2</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>3</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>4</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>5</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>6</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>7</th>
      <td>100</td>
      <td>C</td>
    </tr>
    <tr>
      <th>8</th>
      <td>100</td>
      <td>C</td>
    </tr>
  </tbody>
</table>
</div>



### NaN data
Across all methods in ``toytree`` missing data is specified by any of the following Python types: ``float('nan')``, ``math.nan``, or ``np.nan`` which all return True by ``np.isnan()``.


```python
# all objects that return True by np.isnan() are valid missing values in toytree
import numpy as np
import math

```


```python
print([np.isnan(i) for i in [float('nan'), math.nan, np.nan]])

```

    [True, True, True]


## Feature metadata

A feature's values do not always explain how to interpret them. A body mass
needs units; a discrete character has a set of possible states; a tuple of
ancestral probabilities needs a state order. Store this information once on
the tree with the feature, rather than repeating it on every Node.

The `metadata` argument describes one feature in `set_node_data`. Below,
`habitat` has two named states. Their order will also be available to PCM
fitting and categorical color mapping, even if one state is absent from a
particular sample.



```python
# Create an independent example so the previous features remain unchanged.
metadata_tree = toytree.tree("((a:1,b:1):1,c:2);")
metadata_tree = metadata_tree.set_node_data(
    feature="habitat",
    data={"a": "aquatic", "b": "terrestrial", "c": "aquatic"},
    metadata={
        "state_labels": ("aquatic", "terrestrial"),
        "notes": {"description": "Primary adult habitat"},
    },
)

# This returns a defensive copy: inspect metadata without editing its meaning.
metadata_tree.feature_metadata

```




    {'habitat': {'state_labels': ('aquatic', 'terrestrial'),
      'notes': {'description': 'Primary adult habitat'}}}



For a DataFrame, provide a dictionary keyed by the destination feature names.
Each column can describe different units or state identities. These names are
the final names after any `table_headers` renaming. The entire import is
validated before an in-place update, including tuple-valued probability cells.



```python
import pandas as pd

```


```python
observations = pd.DataFrame(
    {
        "habitat": ["aquatic", "terrestrial", "aquatic"],
        "body_mass": [12.5, 30.0, 18.2],
    },
    index=["a", "b", "c"],
)
metadata_tree = metadata_tree.set_node_data_from_dataframe(
    observations,
    query_column="index",
    metadata={
        "habitat": {"state_labels": ("aquatic", "terrestrial")},
        "body_mass": {"notes": {"units": "g", "description": "Mean adult body mass"}},
    },
)

metadata_tree.feature_metadata

```




    {'habitat': {'state_labels': ('aquatic', 'terrestrial')},
     'body_mass': {'notes': {'units': 'g', 'description': 'Mean adult body mass'}}}



Getters carry metadata with the pandas object: a Series uses
`attrs["metadata"]`, and a multi-feature DataFrame uses
`attrs["feature_metadata"]`. Passing those objects to the setters preserves it.
An explicit metadata dictionary replaces interpretation and notes; an empty
one clears them. Both preserve the feature's node or edge association unless
`association` is explicitly changed. With `metadata=None`, carried pandas metadata takes precedence
over categorical dtype inference, which supplies `state_labels` and
`type="categorical"`. Metadata for an existing feature is otherwise
retained and its new values are validated.

For a posterior feature, use `type="probabilities"` with `state_labels`.
Each nonmissing tuple must have one nonnegative finite entry per state and sum
to one. Reconstruction methods do this automatically. A partial update cannot
change the label order of probability tuples retained on other nodes.



```python
# Tuple entries are P(aquatic) and P(terrestrial), in that order.
metadata_tree = metadata_tree.set_node_data(
    "habitat_anc_posterior",
    data={3: (0.3, 0.7), 4: (0.4, 0.6)},
    metadata={
        "state_labels": ("aquatic", "terrestrial"),
        "type": "probabilities",
    },
)

posterior = metadata_tree.get_node_data("habitat_anc_posterior")
posterior.attrs

```




    {'metadata': {'state_labels': ('aquatic', 'terrestrial'),
      'type': 'probabilities'}}



### Ownership and descriptive notes

The supported tags have distinct roles:

| Tag | What ToyTree uses it for |
| --- | --- |
| `association` | `"node"` (the default) or `"edge"`; edge values follow their edges when rooting changes. |
| <code style="white-space: nowrap">state_labels</code> | Ordered state identities, checked by setters and used by PCM and categorical drawing. |
| `type` | `"categorical"` or `"probabilities"`; probability tuples must match the state order and sum to one. |
| `notes` | Descriptions, units, provenance, or other information for readers. These do not change calculations or convert units. |

Unknown top-level tags raise an error. Put descriptive information under `notes`.
`edge=True` is a convenience for `metadata={"association": "edge"}`.
The existing `tree.edge_features` interface is a live set-like view of this
association: adding or removing a custom feature there updates its metadata.
`dist` and `support` always belong to edges; `name`, `idx`, and `height` belong
to nodes.

### Preserve metadata in saved trees

Tree copies preserve the full schema. CLI tree output preserves metadata by
default. For Python Newick or NEXUS writers, request `include_metadata=True` to add a versioned root comment.
Only features written to the text receive schema entries. Notes must contain
JSON-compatible values, and numeric values still use the requested format
precision. Default text output remains ordinary Newick/NHX.



```python
# Save both values and their interpretation, then restore them together.
text = metadata_tree.write(
    features=["habitat", "body_mass", "habitat_anc_posterior"],
    include_metadata=True,
)
restored = toytree.tree(text)
restored.feature_metadata

```




    {'body_mass': {'notes': {'description': 'Mean adult body mass', 'units': 'g'}},
     'habitat': {'state_labels': ('aquatic', 'terrestrial')},
     'habitat_anc_posterior': {'state_labels': ('aquatic', 'terrestrial'),
      'type': 'probabilities'}}



Removing a feature removes its metadata. Direct assignment such as
`node.habitat = ...` bypasses validation; use the setters when updating a
feature whose labels or probability structure should be checked.


## Using features

See ``range_mapping``, ``color_mapping``, ``annotations``, and many ``pcm`` methods, such as ``simulate``, to see many examples of feature data being used for visualizations or statistical analyses.

## Node vs Edge features

Some features describe nodes; others describe their incoming edges. This distinction matters when [rooting](mod-rooting-data.md), because edge-associated values must follow the same branch as its direction changes. Use `edge_labels` to display a feature at branch midpoints, independently of `node_labels`. The annotation methods add further label and marker layers after drawing.

Edges are indexed by their child nodes. The examples below label every parent–child edge with its child index, including both branches below a bifurcating root. A visible root stem requires explicit selection. For named support inputs with the default mask, equal finite support on the two root-adjacent branches is labeled once because it describes one split. Branch lengths remain separate values and are never deduplicated. See [edge-label options](drawing-options.md#edge_labels) for selection and formatting.


```python
# draw a feature as EDGE data
tree.draw(
    edge_mask=False,
    edge_labels="idx",
    edge_labels_style={"font-size": 18},
);
```


<div class="toyplot" id="t6ed4c2831d3b4f63bd007119f22408bd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="381.5199999999999px" viewBox="0 0 300.0 381.5199999999999" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tda69afe2c6a2476eb9898015d6c302a1"><g class="toyplot-coordinates-Cartesian" id="td8719248e663445988b8b83580aefefa"><clipPath id="tedfbed22a9074cd3b9ed7ee4aa49d44e"><rect x="35.0" y="35.0" width="230.0" height="311.5199999999999"></rect></clipPath><g clip-path="url(#tedfbed22a9074cd3b9ed7ee4aa49d44e)"><g class="toytree-mark-Toytree" id="t8c2389b14b8246b09c9dac1364a38f14"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 94.4 247.6 L 94.4 320.8 L 224.7 320.8" id="7,0" style=""></path><path d="M 181.3 223.3 L 181.3 255.8 L 224.7 255.8" id="5,1" style=""></path><path d="M 181.3 223.3 L 181.3 190.8 L 224.7 190.8" id="5,2" style=""></path><path d="M 137.9 174.5 L 137.9 125.8 L 224.7 125.8" id="6,3" style=""></path><path d="M 51.0 154.2 L 51.0 60.7 L 224.7 60.7" id="8,4" style=""></path><path d="M 137.9 174.5 L 137.9 223.3 L 181.3 223.3" id="6,5" style=""></path><path d="M 94.4 247.6 L 94.4 174.5 L 137.9 174.5" id="7,6" style=""></path><path d="M 51.0 154.2 L 51.0 247.6 L 94.4 247.6" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-EdgeLabels"><g class="toytree-EdgeLabel" transform="translate(159.574,320.779)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-EdgeLabel" transform="translate(203.01,255.769)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-EdgeLabel" transform="translate(203.01,190.76)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-EdgeLabel" transform="translate(181.292,125.751)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-EdgeLabel" transform="translate(137.857,60.7413)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-EdgeLabel" transform="translate(159.574,223.265)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-EdgeLabel" transform="translate(116.139,174.508)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g><g class="toytree-EdgeLabel" transform="translate(72.7025,247.643)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">7</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,320.779)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,255.769)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,190.76)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,125.751)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,60.7413)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>



```python
# draw a feature as EDGE data for the same tree, unrooted.
tree.unroot().draw(
    edge_mask=False,
    edge_labels="idx",
    edge_labels_style={"font-size": 18},
);
```


<div class="toyplot" id="t392ee8cb62934324902e24d5493bfc5b" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="356.68px" viewBox="0 0 300.0 356.68" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t8fffe6a480974490946d8a784cf9c5cf"><g class="toyplot-coordinates-Cartesian" id="tdc4c38fdc0554da0bbbf3a2658e529a6"><clipPath id="t61d9d38ed68e46a0b738cf728c8f9a1a"><rect x="35.0" y="35.0" width="230.0" height="286.68"></rect></clipPath><g clip-path="url(#t61d9d38ed68e46a0b738cf728c8f9a1a)"><g class="toytree-mark-Toytree" id="t0e937876e06f4c558d9199f28ddc0af7"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 51.0 173.4 L 51.0 296.0 L 155.2 296.0" id="7,0" style=""></path><path d="M 120.5 207.7 L 120.5 237.1 L 155.2 237.1" id="5,1" style=""></path><path d="M 120.5 207.7 L 120.5 178.3 L 155.2 178.3" id="5,2" style=""></path><path d="M 85.7 163.6 L 85.7 119.5 L 155.2 119.5" id="6,3" style=""></path><path d="M 51.0 173.4 L 51.0 60.7 L 224.7 60.7" id="7,4" style=""></path><path d="M 85.7 163.6 L 85.7 207.7 L 120.5 207.7" id="6,5" style=""></path><path d="M 51.0 173.4 L 51.0 163.6 L 85.7 163.6" id="7,6" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-EdgeLabels"><g class="toytree-EdgeLabel" transform="translate(103.108,295.95)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">0</text></g><g class="toytree-EdgeLabel" transform="translate(137.857,237.145)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">1</text></g><g class="toytree-EdgeLabel" transform="translate(137.857,178.34)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">2</text></g><g class="toytree-EdgeLabel" transform="translate(120.482,119.535)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">3</text></g><g class="toytree-EdgeLabel" transform="translate(137.857,60.7299)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">4</text></g><g class="toytree-EdgeLabel" transform="translate(103.108,207.743)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">5</text></g><g class="toytree-EdgeLabel" transform="translate(68.3589,163.639)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:18.0px;font-weight:300;vertical-align:baseline;white-space:pre">6</text></g></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(155.231,295.95)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(155.231,237.145)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(155.231,178.34)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(155.231,119.535)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,60.7299)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Annotation methods can also be used to plot edge data. See the annotation docs.


```python
# annotate a tree with EDGE data
canvas, axes, mark = tree.draw()
tree.annotate.add_edge_labels(axes=axes, labels="idx", font_size=18, mask=False);
```


<div class="toyplot" id="t0ab70b08ceb8404dab37ef2f389486bd" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="tfcc4a0b002df4a49b5c584b84b8cc0b6"><g class="toyplot-coordinates-Cartesian" id="tb5c3b89f2226483c9f0b9de7426e10b9"><clipPath id="t51cbdef24deb4444bc0ed39a5434c847"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t51cbdef24deb4444bc0ed39a5434c847)"><g class="toytree-mark-Toytree" id="tc89cedd0f6d44a48b9f4523d1d617933"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 94.4 171.1 L 94.4 214.3 L 224.7 214.3" id="7,0" style=""></path><path d="M 181.3 156.7 L 181.3 175.9 L 224.7 175.9" id="5,1" style=""></path><path d="M 181.3 156.7 L 181.3 137.5 L 224.7 137.5" id="5,2" style=""></path><path d="M 137.9 127.9 L 137.9 99.1 L 224.7 99.1" id="6,3" style=""></path><path d="M 51.0 115.9 L 51.0 60.7 L 224.7 60.7" id="8,4" style=""></path><path d="M 137.9 127.9 L 137.9 156.7 L 181.3 156.7" id="6,5" style=""></path><path d="M 94.4 171.1 L 94.4 127.9 L 137.9 127.9" id="7,6" style=""></path><path d="M 51.0 115.9 L 51.0 171.1 L 94.4 171.1" id="8,7" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(224.728,214.344)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r0</text></g><g class="toytree-TipLabel" transform="translate(224.728,175.922)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r1</text></g><g class="toytree-TipLabel" transform="translate(224.728,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r2</text></g><g class="toytree-TipLabel" transform="translate(224.728,99.0778)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r3</text></g><g class="toytree-TipLabel" transform="translate(224.728,60.6555)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">r4</text></g></g></g><g class="toyplot-mark-Text" id="t4c34b43ed31c44909c7c83d88c191fc0"><g class="toyplot-Series"><g class="toyplot-Datum" transform="translate(159.5744915342484,214.34449734970275)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">0</text></g><g class="toyplot-Datum" transform="translate(203.01046632657867,175.92224867485137)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">1</text></g><g class="toyplot-Datum" transform="translate(203.01046632657867,137.5)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">2</text></g><g class="toyplot-Datum" transform="translate(181.29247893041355,99.07775132514863)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">3</text></g><g class="toyplot-Datum" transform="translate(137.8565041380833,60.655502650297265)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">4</text></g><g class="toyplot-Datum" transform="translate(159.5744915342484,156.7111243374257)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">5</text></g><g class="toyplot-Datum" transform="translate(116.13851674191817,127.89443783128715)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">6</text></g><g class="toyplot-Datum" transform="translate(72.70254194958792,171.11946759049496)"><text x="-5.0040000000000004" y="4.599" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:18.0px;font-weight:300;opacity:1;stroke:none;vertical-align:baseline;white-space:pre">7</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


## Inspect and edit metadata from the command line

For example, `traits.tsv` contains these tab-separated columns. Probability
cells are JSON arrays; the first component represents forest and the second
grassland. Parsing a JSON array alone does not declare this interpretation.

```text
name	mass	sample_id	habitat	habitat_probs
a	1.5	001	forest	[0.9, 0.1]
b	2.0	002	grassland	[0.2, 0.8]
```

Parse `mass` explicitly as float and the identifier and habitat as strings,
then declare categorical and probability types on the loaded features:

```bash
toytree load-data -i tree.nwk --table traits.tsv \
    --column-dtype mass=float --column-dtype sample_id=str \
    --column-dtype habitat=str --column-dtype habitat_probs=json \
  | toytree set-data -f habitat --type categorical \
      --state-labels forest grassland \
  | toytree set-data -f habitat_probs --type probabilities \
      --state-labels forest grassland > annotated.nwk

toytree get-data -i annotated.nwk --metadata
toytree get-data -i annotated.nwk -f habitat_probs --long
```

`float` and `str` describe stored values; `categorical` and `probabilities`
describe their interpretation. Ordinary numerical measurements such as mass
need no `type` declaration. Explicit state labels fix probability component
order and allow categories absent from the observed rows.

Metadata flags patch existing interpretation without changing values. Use
`--association edge` for edge features and `--note units=g` for descriptive
notes. See the [CLI guide](cli-data.md#edit-one-feature) for editing, validation,
and lossless JSON transfer.
In the CLI, omit `--nodes`, `--features`, and `--set` when unused; explicit
flags require values. `get-data --float-format %.3f` formats floating-point
cells for display, while `--json` preserves exact typed records and ignores
presentation options. Python empty selections remain valid: `nodes=[]`
selects no nodes. See [selection and formatting](cli-data.md#inspect-values-and-metadata).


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
traits = io.StringIO(
    "name\tmass\tsample_id\thabitat\thabitat_probs\n"
    "a\t1.5\t001\tforest\t[0.9, 0.1]\n"
    "b\t2.0\t002\tgrassland\t[0.2, 0.8]\n"
)
```


```python
observed = observed.load_data(
    traits, format="tsv",
    column_dtypes={
        "mass": "float", "sample_id": "str",
        "habitat": "str", "habitat_probs": "json",
    },
)
```


```python
# Declare states independently of the TSV parsing dtypes.
observed = observed.set_node_data(
    "habitat",
    metadata={"type": "categorical", "state_labels": ("forest", "grassland")},
    metadata_mode="update",
)

# Probability components must follow this declared order.
observed = observed.set_node_data(
    "habitat_probs",
    metadata={"type": "probabilities", "state_labels": ("forest", "grassland")},
    metadata_mode="update",
)
```


```python
observed = observed.set_node_data(
    "habitat", metadata={"notes": {"source": "field survey"}}, metadata_mode="update",
)
```


```python
observed.get_node_data(["mass", "sample_id", "habitat", "habitat_probs"], view="metadata")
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
      <th>mass</th>
      <td>node</td>
      <td>float</td>
      <td></td>
      <td>()</td>
      <td>2</td>
      <td>0</td>
      <td>3</td>
      <td>{}</td>
    </tr>
    <tr>
      <th>sample_id</th>
      <td>node</td>
      <td>str</td>
      <td></td>
      <td>()</td>
      <td>2</td>
      <td>0</td>
      <td>3</td>
      <td>{}</td>
    </tr>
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
    <tr>
      <th>habitat_probs</th>
      <td>node</td>
      <td>list</td>
      <td>probabilities</td>
      <td>(forest, grassland)</td>
      <td>2</td>
      <td>0</td>
      <td>3</td>
      <td>{}</td>
    </tr>
  </tbody>
</table>
</div>




```python
observed.get_node_data(["mass", "sample_id", "habitat", "habitat_probs"], nodes=[0, 1], dtype=object)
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
      <th>mass</th>
      <th>sample_id</th>
      <th>habitat</th>
      <th>habitat_probs</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>1.5</td>
      <td>001</td>
      <td>forest</td>
      <td>[0.9, 0.1]</td>
    </tr>
    <tr>
      <th>1</th>
      <td>2.0</td>
      <td>002</td>
      <td>grassland</td>
      <td>[0.2, 0.8]</td>
    </tr>
  </tbody>
</table>
</div>



## Preview tip features in the terminal

A text preview can place selected features beside each tip. Sparse observations
remain blank; `missing` makes them visible. Highlight queries refer to original
node identities, and ladderization affects only the display. Use the data
inspection methods above for full metadata and probability tables.



```python
observed.view(
    width=60,
    features=["idx", "habitat", "sample_id"],
    feature_formats={"idx": "{:02d}"},
    missing="?",
    highlight_nodes=["name:a"],
)

```

                                      idx  habitat    sample_id
                   ┌━━━━━━━━━━━━━━━a  00   forest     001
    ┌──────────────┤
    │              └───────────────b  01   grassland  002
    │
    └──────────────────────────────c  02   ?          ?


The same preview can be inserted between CLI commands without changing the
tree passed downstream. `--pass-through` sends the preview to stderr and the
metadata-preserving tree to stdout; `-o preview.txt` saves the preview instead.
Preview output must be separate from the input tree file, including file aliases.
Use `-f` for columns and `-n` for branch selection; `--heavier` requires
`--heavy` or a node selection.

```bash
toytree load-data -i TREE.nwk --table traits.tsv \
  | toytree view --features idx habitat --pass-through \
  | toytree draw --tip-labels-colors habitat -o figure.svg
```

See the [CLI view guide](cli-trees.md#preview-an-intermediate) for routing, terminal width,
selection, and formatting. Internal-node and edge labels remain in the
graphical drawing and annotation APIs.


## Rename node labels

`relabel` transforms the `name` feature while preserving topology, branch lengths,
support, and other data. It considers tips by default; `tips_only=False` includes
internal nodes. Queries and mapping selectors resolve before any names change.
The method validates every replacement before assigning names, so a failed
`inplace=True` call leaves the tree unchanged.



```python
# Transform a selected tip without changing its scientific features.
renamed = observed.relabel(queries="a", fn=lambda name: "species_" + name)

```


```python
renamed.get_node_data(["name", "habitat", "mass"])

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
      <th>name</th>
      <th>habitat</th>
      <th>mass</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>0</th>
      <td>species_a</td>
      <td>forest</td>
      <td>1.5</td>
    </tr>
    <tr>
      <th>1</th>
      <td>b</td>
      <td>grassland</td>
      <td>2.0</td>
    </tr>
    <tr>
      <th>2</th>
      <td>c</td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>3</th>
      <td></td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
    <tr>
      <th>4</th>
      <td></td>
      <td>NaN</td>
      <td>NaN</td>
    </tr>
  </tbody>
</table>
</div>



For explicit replacements, `imap` accepts a mapping or a headerless TSV file
with selector and replacement columns. Each selector must match one tip; use
`idx:` to disambiguate repeated names and `name:` for numeric names. Replacements
apply within `queries` and override delimiter processing, callable transforms,
and drawing markup. Unmatched entries warn by default in Python;
`allow_unmatched=False` makes them errors.



```python
mapped = observed.relabel(
    imap={"a": "Species A", "idx:1": "Species B"},
    allow_unmatched=False,
    require_unique=True,
)

```


```python
mapped.draw();

```


<div class="toyplot" id="t3f5b48f08ec54f8dbee26c010d4358c2" style="text-align:center"><svg class="toyplot-canvas-Canvas" xmlns:toyplot="http://www.sandia.gov/toyplot" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns="http://www.w3.org/2000/svg" width="300.0px" height="275.0px" viewBox="0 0 300.0 275.0" preserveAspectRatio="xMidYMid meet" style="background-color:transparent;border-color:#292724;border-style:none;border-width:1.0;fill:rgb(16.1%,15.3%,14.1%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;opacity:1.0;stroke:rgb(16.1%,15.3%,14.1%);stroke-opacity:1.0;stroke-width:1.0" id="t0a59824f5d8c4b4bb47ba77f5a83d499"><g class="toyplot-coordinates-Cartesian" id="tb17b42b05a524ca8954783d0d2bb997e"><clipPath id="t8f8c41527ce649fe90601c404d540ab3"><rect x="35.0" y="35.0" width="230.0" height="205.0"></rect></clipPath><g clip-path="url(#t8f8c41527ce649fe90601c404d540ab3)"><g class="toytree-mark-Toytree" id="ta29972daa7bd4f2590597bbff2921488"><g class="toytree-Edges" style="stroke:rgb(14.5%,14.5%,14.5%);stroke-opacity:1.0;stroke-linecap:round;stroke-linejoin:round;stroke-width:2.0;fill:none"><path d="M 116.1 177.7 L 116.1 217.8 L 181.2 217.8" id="3,0" style=""></path><path d="M 116.1 177.7 L 116.1 137.5 L 181.2 137.5" id="3,1" style=""></path><path d="M 51.0 117.4 L 51.0 57.2 L 181.2 57.2" id="4,2" style=""></path><path d="M 51.0 117.4 L 51.0 177.7 L 116.1 177.7" id="4,3" style=""></path></g><g class="toytree-AdmixEdges" style="fill:rgb(0.0%,0.0%,0.0%);fill-opacity:0.0;stroke:rgb(90.6%,54.1%,76.5%);stroke-opacity:0.6;font-size:14px;stroke-linecap:round;stroke-width:5"></g><g class="toytree-Nodes" style="fill:rgb(40.0%,76.1%,64.7%);fill-opacity:1.0;stroke:rgb(14.9%,14.9%,14.9%);stroke-opacity:1.0;stroke-width:1.5"></g><g class="toytree-TipLabels" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;font-family:Helvetica;font-size:12px;font-weight:300;vertical-align:baseline;white-space:pre;stroke:none"><g class="toytree-TipLabel" transform="translate(181.212,217.8)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">Species A</text></g><g class="toytree-TipLabel" transform="translate(181.212,137.5)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">Species B</text></g><g class="toytree-TipLabel" transform="translate(181.212,57.2)"><text x="15.0" y="3.066" style="fill:rgb(14.5%,14.5%,14.5%);fill-opacity:1.0;stroke:rgb(0.0%,0.0%,0.0%);stroke-opacity:0.0;font-family:Helvetica;font-size:12.0px;font-weight:300;vertical-align:baseline;white-space:pre">c</text></g></g></g></g></g></svg><div class="toyplot-behavior"><script>(function()
{
var modules={};
})();</script></div></div>


Use `strict=True` to reject missing delimiter parts and empty replacements.
Without it, Python retains the historical behavior of skipping missing parts
and leaving names unchanged when replacements are empty. Empty input names are
skipped by bulk transforms; explicit mappings can name empty tips.

The [CLI relabel workflow](cli-trees.md#rename-node-labels) uses strict validation
and atomic output by default. `italic=True` and `bold=True` store markup in names;
these are persistent edits rather than drawing-only options. Use `set_node_data("name", ...)` for
intentional clearing or other direct assignments.


CLI mapping files are loaded and structurally validated before reading the tree. Selector matching, overlapping mappings, and selected replacement names are checked against the original tree. `relabel --schema` describes these stages and output conventions.
