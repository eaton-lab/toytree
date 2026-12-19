#!/usr/bin/env python

"""Function to get data from all Nodes in a tree.

Data is returned as a pandas Dataframe and any value can be imputed
for missing values for Nodes that do not have assigned data for a
feature.
"""

from typing import Any, Optional, Sequence, TypeVar, Union

import numpy as np
import pandas as pd

from toytree import Node, ToyTree
from toytree.core.apis import add_toytree_method

Query = TypeVar("Query", int, str, Node)


@add_toytree_method(ToyTree)
def get_node_data(
    tree: ToyTree,
    feature: Union[str, Sequence[str], None] = None,
    missing: Union[Any, Sequence[Any], None] = None,
    *,
    view: str = "values",
    nodes=None,
    dtype=None,
) -> Union[pd.DataFrame, pd.Series]:
    """Return a Mapping of one or more selected features in the tree.

    This function is convenient for accessing data in tabular
    format, but is slower than accessing data directly from Nodes,
    for example during a traversal, because it spends time checking
    for Nodes with missing values and type-checking missing values.
    See Documentation for accessing data from Nodes.

    Setting complex objects to Node data, such as lists or sets,
    rather than float, int, or str, should generally work fine,
    but beware that this function will not attempt to automatically
    check or fill missing values for these data.

    Parameters
    ----------
    feature: str, Sequence[str], or None
        One or more features of Nodes to get data for. Features
        include the default Node features (idx, name, height, dist,
        support) as well as any attribute that has been set to
        a Node (except attrs with names that start with an '_'.)
    missing: Any, Sequence[Any], or None
        A value to use for missing data (Nodes that do not have
        the feature). Default arg is None which will automatically
        set missing data to `np.nan`. Example: you can set the
        missing values to a default value like 0 for an int feature
        or by entering 0, or you can enter a list of values to
        set default missing for all features.

    view : {"values", "metadata", "long"}, keyword-only
        Values retains the usual Series/DataFrame behavior. Metadata returns a
        feature-indexed table of declarations and selected-node coverage. Long
        returns node/state/probability rows in declared state order and requires
        probability features. Inspection views always return DataFrames. The
        metadata view's dtype column lists observed value representations (which
        can be mixed); type reports scientific interpretation, such as categorical
        or probabilities. Neither column changes the stored values.
    nodes : query or sequence of queries, optional
        Existing Python node queries; selected rows remain in node-index order.
        An empty sequence selects no nodes. Metadata remains feature-wide.
    dtype : pandas dtype, optional
        Values view only. Pass object to avoid numeric coercion. This preserves
        value types but does not encode attribute absence like typed JSON does.

    Returns
    -------
    pd.DataFrame or pd.Series
        If a single feature is selected then a pd.Series will be
        returned with node 'idx' attributes as the index and the
        selected feature name assigned to ``Series.name``. Feature metadata
        is copied into ``Series.attrs["metadata"]``. For multiple features,
        ``DataFrame.attrs["feature_metadata"]`` is keyed by feature name.
        If multiple features are selected (or None, which selects
        all features) then a pd.DataFrame is returned with all
        node 'idx' attributes as the index and feature names as
        the column labels. Metadata copies are independent of the tree.
        Pandas infers output dtypes from values; categorical dtypes are not
        reconstructed from metadata, and missing values can promote integers
        to floats. Pass the returned object to a setter to retain its metadata;
        CSV export does not preserve these attrs or categorical declarations.

    See Also
    --------
    `get_feature_dict`, `set_node_data`, `get_tip_data`.

    Examples
    --------
    Add a new feature to some nodes and fetch data for all nodes.
    >>> tree = toytree.rtree.unittree(10)
    >>> tree = tree.set_node_data("trait1", {0: "A", 1: "B"})
    >>> tree = tree.set_node_data("trait2", {2: 3.5, 3: 5.0})
    >>> data1 = tree.get_tip_data(feature="trait1", missing="C")
    >>> data2 = tree.get_tip_data(feature="trait2")
    """
    from toytree.utils import ToytreeError

    if view not in {"values", "metadata", "long"}:
        raise ToytreeError("view must be 'values', 'metadata', or 'long'.")
    if nodes is None:
        selected = list(tree)
    else:
        queries = (
            [nodes] if isinstance(nodes, (str, int, np.integer, Node)) else list(nodes)
        )
        indices = {n.idx for n in tree.get_nodes(*queries)} if queries else set()
        selected = [n for n in tree if n.idx in indices]
    if view != "values":
        from .inspection import long_rows, metadata_rows
        from .interchange import selected_features

        if dtype is not None or missing is not None:
            raise ToytreeError("dtype and missing apply only to the values view.")
        features = selected_features(
            tree, [feature] if isinstance(feature, str) else feature
        )
        if view == "metadata":
            columns = [
                "feature",
                "association",
                "dtype",
                "type",
                "state_labels",
                "present",
                "missing",
                "absent",
                "notes",
            ]
            return pd.DataFrame(
                metadata_rows(tree, selected, features), columns=columns
            ).set_index("feature")
        return pd.DataFrame(
            long_rows(tree, selected, features),
            columns=["idx", "name", "feature", "state", "probability"],
            dtype=object,
        )

    # Note: tried storing missing as pd.NA which allows not having to
    # convert the dtype of other values from e.g., int to float. BUT, if
    # <NA> gets converted to a string for plottig it causes total havoc
    # on the HTML. And anyways it looks weird to have a mix of NaN
    # and <NA> in the data table. So I chose np.nan instead of pd.NA.
    # Also pd.NA is very slow compared to np.nan.

    # TODO: AVOID FORMATTING FOR COMPLEX FEATURE TYPES (E.G., DICT, SET, ETC).

    # select one or more features to fetch values for
    if feature is None:
        features = tree.features
    elif isinstance(feature, (list, tuple)):
        features = feature
    else:
        features = [feature]

    # create a list of missing values for subs
    if missing is None:
        missing = [np.nan] * len(features)
    elif isinstance(missing, (list, tuple)):
        assert len(missing) == len(features), (
            "when entering multiple missing values it must be the same "
            "length as the number of features"
        )
    else:
        missing = [missing] * len(features)

    # check for bad user features
    for feat in features:
        if feat not in tree.features:
            raise ValueError(f"feature '{feature}' not in tree.features.")

    # store as ordered lists, and let pd.Series convert to dtype
    metadata_snapshot = tree.feature_metadata
    data = {}
    for fidx, feat in enumerate(features):
        # fill ordered list with Node value or missing value
        ofeat = []
        miss = missing[fidx]

        # if miss is None then find auto-filling type. This is
        # quite slow (milliseconds) making this not the recommended
        # method for quick data fetching, as explained in docs.
        # if miss is None:
        #     values = [getattr(self[nidx], feat, None) for nidx in range(self.nnodes)]
        #     types = [type(i) for i in values if i is not None]

        # get value or set to missing
        for node in selected:
            value = getattr(node, feat, miss)

            # if the actual value is nan then replace with miss
            try:
                if np.isnan(value):
                    value = miss
            except (TypeError, ValueError):
                pass
            ofeat.append(value)

        # allow pandas to infer dtype
        series = pd.Series(
            ofeat, name=feat, index=[n.idx for n in selected], dtype=dtype
        )
        metadata = metadata_snapshot.get(feat)
        if metadata is not None:
            series.attrs["metadata"] = metadata

        # store Series to a dict
        data[feat] = series

    # if a single feature was selected return as a Series else DataFrame
    if len(features) == 1:
        return data[features[0]]
    frame = pd.DataFrame(data)
    frame.attrs["feature_metadata"] = {
        key: val for key, val in metadata_snapshot.items() if key in features
    }
    return frame


@add_toytree_method(ToyTree)
def get_tip_data(
    tree: ToyTree,
    feature: Union[str, Sequence[str], None] = None,
    missing: Optional[Any] = None,
    names: bool = False,
) -> pd.DataFrame:
    """Return Mapping of one or more selected features from leaf nodes.

    Parameters
    ----------
    feature: str, Iterable[str], or None
        One or more features of Nodes to get data for.
    missing: Any
        A value to use for missing data (nodes that do not have
        the feature). Default arg is None which will automatically
        use np.nan for missing scalar values.
        Any value can be entered here to replace missing data.
    names: bool
        Use tip label names as the index. A ValueError is raised if
        duplicate names are present.

    Returns
    -------
    data: pd.DataFrame or pd.Series
        If a single feature is selected then a pd.Series will be
        returned with tip node 'idx' attributes as the index, unless
        names=True is used. If multiple features are selected (or None,
        which selects all features) then a pd.DataFrame is returned
        with feature names as column labels. Metadata is copied into pandas
        attrs as in get_node_data; categorical dtypes are not reconstructed.

    Examples
    --------
    Add a new feature to some nodes and fetch data for all nodes.
    >>> tree = toytree.rtree.unittree(10)
    >>> tree = tree.set_node_data("trait1", {0: "A", 1: "B"})
    >>> tree = tree.set_node_data("trait2", {2: 3.5, 3: 5.0})
    >>> data1 = tree.get_tip_data(feature="trait1", missing="C")
    >>> data2 = tree.get_tip_data(feature="trait2")

    See Also
    --------
    get_feature_dict
        Get a dict mapping any node feature to another.
    set_node_data
        Set a feature value to one or more Nodes in a ToyTree.

    Note
    ----
    This function is convenient for accessing data in tabular
    format, but is slightly slower than accessing data directly
    from Nodes because it spends time type-checking missing data.
    """
    data = tree.get_node_data(feature, missing).iloc[: tree.ntips]
    if names:
        labels = tree.get_tip_labels()
        if len(set(labels)) != len(labels):
            raise ValueError(
                "cannot return name-labeled tip data b/c names are not unique"
            )
        data.index = labels
    return data


if __name__ == "__main__":
    import toytree

    toytree.set_log_level("INFO")

    tree = toytree.rtree.unittree(ntips=10)

    # tree = tree.set_node_data("x", {11: "red"}, default="blue", inherit=True)
    # print(get_node_data(tree, 'x'))

    tree = tree.set_node_data("x", {11: "red"}, inherit=True)
    print(get_node_data(tree, "x", missing="red"))
