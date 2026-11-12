#!/usr/bin/env python

"""Function to set data to all Node objects in a tree."""

from __future__ import annotations

from collections.abc import Mapping as MappingABC
from numbers import Integral
from typing import TYPE_CHECKING, Any, Mapping, Sequence, TypeVar, Union

from toytree import Node, ToyTree
from toytree.core.apis import add_toytree_method
from toytree.data._src.expand_node_mapping import expand_node_mapping
from toytree.data._src.metadata import (
    is_missing_scalar,
    metadata_from_data,
    resolve_metadata,
    validate_feature_values,
)
from toytree.utils import ToytreeError

if TYPE_CHECKING:
    import pandas as pd

Query = TypeVar("Query", int, str, Node)


INVALID_SET_NODE_DATA_TYPE = """
Invalid 'data' arg to set_node_data(). Must be either a Mapping or a Series
of length nnodes. This appears to be a Series of len={} while nnodes={}.\
"""


@add_toytree_method(ToyTree)
def set_node_data(
    tree: ToyTree,
    feature: str,
    data: Mapping[Query, Any] | pd.Series | Sequence[Any] = None,
    default: Any = None,
    inherit: bool = False,
    allow_unmatched_queries: bool = False,
    inplace: bool = False,
    edge: bool = False,
    *,
    metadata: Mapping[str, Any] | None = None,
    metadata_mode: str = "replace",
) -> ToyTree:
    """Create or modify features (data) set to Nodes in a ToyTree.

    Features can be set on all or only some Nodes. In the latter case
    a value for Nodes with missing features can be imputed when you
    call the function `get_node_data`. Some features used internally
    are protected from modification (e.g., idx, up, children), but
    other base features such as name, dist, height, and support can be
    modified, and any new named feature can be created or modified.
    Note that a modified tree copy is returned unless `inplace=True`.

    Parameters
    ----------
    tree: ToyTree
        The tree on which to set node data.
    feature: str
        The name of the node attribute to create or modify.
    data: Mapping, pd.Series, or Sequence
        A mapping of {Node Query: value} for one or more Nodes. A pandas
        Series uses its index as node queries. Other sequences must contain
        one value per Node in Node idx traversal order.
    default: Any
        Optionally set a default value to all Nodes not included in
        data mapping.
    inherit: bool
        If inherit is True then feature values entered as a mapping to
        internal Nodes will also be applied to their descendant Nodes,
        allowing for easy assignment of values to clades.
    allow_unmatched_queries: bool
        If True, query strings that match no node names are ignored.
        Unmatched queries are logged to logger.debug.
    inplace: bool
        If True the tree data is modified inplace and returned, else
        the original tree data is unchanged and a copy is returned.
    edge: bool
        If True the data is stored as an edge feature, meaning it will
        be re-polarized during re-rooting operations, just like for
        'dist' and 'support' values. This sets association="edge" in
        the feature metadata; an explicit association="node" conflicts.

    metadata : Mapping[str, Any] | None, keyword-only
        Explicit mappings replace interpretation and notes; {} clears them.
        Ownership is retained unless association="node" or "edge" is supplied.
        None reads Series.attrs["metadata"] or per-feature metadata carried
        in attrs["feature_metadata"]. Without carried metadata, a categorical
        dtype supplies state_labels (including unused categories) and
        type="categorical"; otherwise existing metadata is retained.
        Categories must be all strings or all non-Boolean integers. Category
        order identifies states but does not select an ordinal model.
        state_labels declares ordered categorical identities; type is
        "categorical" or "probabilities" (tuples in that order). Descriptions,
        provenance, and units belong under notes and have no computational
        effect. Unknown tags and invalid values are rejected before assignment.
        Direct Node attribute edits bypass these checks.

    metadata_mode : {"replace", "update"}, keyword-only
        Explicit metadata replaces interpretation by default. Update mode retains
        unspecified fields and merges notes by key. An empty mapping clears in
        replacement mode and does nothing in update mode. Declaring categorical
        data without labels retains an existing declaration or infers sorted
        nonmissing string or integer states from the complete resulting feature.
        Probability labels are never inferred.

    Notes
    -----
    Data can be set to Nodes by entering `data` as either a Mapping or
    as a Series of values. These two options differ slightly and are
    described below.

    Mapping: Values can be set by providing a 'mapping' (e.g., dict or
    pd.Series) with Node queries (i.e., Node, idx label, str name, or
    name regular expression) mapped to feature values for any number
    of Nodes. The 'default' option can be used to set a value to all
    Nodes not specified in the mapping. Otherwise, any Nodes not in
    the data arg will not have values set, and will maintain either no
    attribute for this feature, or any existing attribute.

    Sequence: Alternatively, data can be set to Nodes on a tree as a
    sequence (e.g., list, np.ndarray) of values instead of a Mapping.
    In this case the sequence must be len=nnodes, and the values should
    be listed in Node idx traversal order. The 'default' arg value will
    still apply to any Nodes given a value of None.

    See Also
    --------
    `get_node_data`

    Examples
    --------
    Set data to Nodes using a variety of Node query dicts
    >>> tree = toytree.rtree.unittree(ntips=10)
    >>> new = tree.set_node_data(feature="Ne", default=5000)
    >>> new = tree.set_node_data(feature="Ne", data={0:1e5, 1:1e6, 2:1e3})
    >>> new = tree.set_node_data(feature="Ne", data={0:1e5, 1:1e6}, default=5000)
    >>> new = tree.set_node_data(feature="Ne", data={'r0':1e5, 'r1':1e6})
    >>> new = tree.set_node_data(feature="Ne", data={'~r[0-5]+': 1e5})
    >>> new = tree.set_node_data("state", {10: "A", 11: "B"}, inherit=True)

    or, set data to Nodes as a list/ndarray/pd.Series
    >>> new = tree.set_node_data("X", range(tree.nnodes))
    """
    # Resolve metadata before converting Series observations to a plain mapping.
    entered_metadata = (
        metadata if metadata is not None else metadata_from_data(data, feature)
    )
    old_metadata = getattr(tree, "_feature_metadata", {}).get(feature, {})
    if (
        isinstance(metadata, MappingABC)
        and metadata.get("type") == "categorical"
        and "state_labels" not in metadata
        and "state_labels" not in old_metadata
    ):
        carried = metadata_from_data(data, feature)
        if carried and "state_labels" in carried:
            entered_metadata = {**metadata, "state_labels": carried["state_labels"]}

    if metadata_mode not in {"replace", "update"}:
        raise ToytreeError("metadata_mode must be 'replace' or 'update'.")

    # immutable; do not allow modifying topology attributes
    if feature in ["idx", "up", "children"]:
        raise ToytreeError(
            f"cannot modify '{feature}' feature because it affects the "
            "tree topology. To modify topology see `toytree.mod` "
            "subpackage functions."
        )

    # try to convert data to a Dict[Node, Any] if it is a dict-like
    if data is None:
        mapping = {}
    else:
        # for dict, pd.Series, ... but not list-like
        if isinstance(data, MappingABC):
            raw_mapping = dict(data)
        # for list/ndarray like data
        else:
            try:
                raw_mapping = dict(data)
            except (TypeError, ValueError):
                # Sequence-like data in idx order (e.g., list/ndarray) should map
                # directly to node indices when its length matches nnodes.
                if not len(data) == tree.nnodes:
                    msg = INVALID_SET_NODE_DATA_TYPE.format(len(data), tree.nnodes)
                    raise ToytreeError(msg)
                raw_mapping = dict(zip(range(tree.nnodes), data))

        try:
            mapping = expand_node_mapping(
                tree,
                raw_mapping,
                allow_unmatched=allow_unmatched_queries,
            )
        except ValueError as exc:
            # preserve specific node-query mismatch errors
            raise ToytreeError(str(exc)) from exc
        except Exception as exc:
            raise ToytreeError(INVALID_SET_NODE_DATA_TYPE) from exc

    # make a copy of ToyTree to return
    tree = tree if inplace else tree.copy()

    # copy mapping to {int: value} and optionally map to descendants
    ndict = {}

    # sort {Node: feat} keys into reverse idx order for inherit=True
    nkeys = sorted(mapping, reverse=True, key=lambda x: x._idx)

    # fill new dict w/ inherited values
    for node in nkeys:
        value = mapping[node]
        ndict[node._idx] = value
        if inherit is True:
            for desc in node.iter_descendants():
                ndict[desc._idx] = value

    # map {Node: default} for Nodes not in ndict
    if default is not None:
        for node in tree:
            if node._idx not in ndict:
                ndict[node._idx] = default

    # Validate the complete resulting feature, including values retained by a
    # partial update. A new tuple order cannot relabel untouched probabilities.
    retained = [getattr(node, feature, None) for node in tree if node.idx not in ndict]
    resolved_metadata = resolve_metadata(
        tree,
        feature,
        entered_metadata,
        edge=edge,
        mode=metadata_mode if metadata is not None else "replace",
        values=list(ndict.values()) + retained,
    )
    if (
        old_metadata.get("type") == "probabilities"
        and "state_labels" in resolved_metadata
        and old_metadata.get("state_labels") != resolved_metadata.get("state_labels")
        and any(not is_missing_scalar(value) for value in retained)
    ):
        raise ToytreeError(
            "Changing posterior state_labels requires replacing "
            "all existing probability tuples."
        )
    validate_feature_values(list(ndict.values()) + retained, resolved_metadata)

    # special mod submodule method for height modifications
    if feature == "height":
        height_map = {i: j for (i, j) in ndict.items() if j is not None}
        tree = tree.mod.edges_set_node_heights(height_map, inplace=inplace)
        tree._feature_metadata = tree.feature_metadata
        if resolved_metadata:
            tree._feature_metadata[feature] = resolved_metadata
        else:
            tree._feature_metadata.pop(feature, None)
        return tree

    # dist is immutable, but allow it here, and do an update.
    if feature == "dist":
        feature = "_dist"

    # add value to Nodes as a feature. If the value can be copied,
    # e.g., a dict, array, etc., then assign copies, otherwise if
    # this object is changed it affects the value of multiple Nodes
    for nidx, value in ndict.items():
        if hasattr(value, "copy"):
            setattr(tree[nidx], feature, value.copy())
        else:
            setattr(tree[nidx], feature, value)

    tree._feature_metadata = tree.feature_metadata
    metadata_key = "dist" if feature == "_dist" else feature
    if resolved_metadata:
        tree._feature_metadata[metadata_key] = resolved_metadata
    else:
        tree._feature_metadata.pop(metadata_key, None)

    # if dist was mod'd then must call update
    if feature == "_dist":
        tree._update()
    return tree


@add_toytree_method(ToyTree)
def set_node_data_from_dataframe(
    tree: ToyTree,
    table: pd.DataFrame,
    query_column: Union[int, str, None] = None,
    query_is_regex: bool = False,
    table_headers: Sequence[str] | None = None,
    allow_unmatched_queries: bool = False,
    inplace: bool = False,
    *,
    metadata: Mapping[str, Mapping[str, Any]] | None = None,
    metadata_mode: str = "replace",
    replace: bool = False,
) -> ToyTree:
    """Set new features on Nodes of a ToyTree from a DataFrame.

    The DataFrame can store node queries in either the index or one
    selected column. By default, a non-RangeIndex supplies the queries.
    With a RangeIndex, the first column supplies queries only if its name
    is query, idx, or name (case-insensitive), or table_headers is supplied.
    Otherwise the index supplies queries. All other columns become features.

    Query values can be idx labels (integers), exact names, or regular
    expressions (toytree convention: strings prefixed with "~"). Regex
    queries can match multiple nodes.

    This function parses the DataFrame and applies the function
    `set_node_data()` for each column.

    Parameters
    ----------
    table: pd.DataFrame
        A DataFrame with data to be applied to Nodes of a ToyTree.
    query_column: int | str | None
        Optional query source column. If None, query source is inferred
        as described above. Set to "index" to force index queries, a column
        name to select that column, or an integer for its positional index.
    query_is_regex: bool
        If True, string queries not already prefixed with "~" are
        converted to regex queries by prepending "~".
    table_headers: Sequence[str] | None
        Optional feature names to apply to parsed feature columns.
        Length must match the number of parsed feature columns.
    allow_unmatched_queries: bool
        If True, query strings that match no node names are ignored.
        Unmatched queries are logged to logger.debug.
    inplace: bool
        Modify this tree if True; otherwise return an independent copy.
    metadata : Mapping[str, Mapping[str, Any]] | None, keyword-only
        Metadata keyed by final feature names (after table_headers). Each
        explicit entry replaces that feature's metadata; an empty entry clears
        interpretation and notes while retaining node/edge association.
        Unspecified entries use table.attrs["feature_metadata"] keyed by
        original column names, carried Series metadata, categorical column
        declarations, or existing tree metadata, in that order. A categorical
        dtype supplies state_labels and type="categorical", retaining
        unused categories. Other dtypes do not imply semantic metadata.
        All columns are validated before an inplace update. Tuple probability
        cells require explicit state_labels and type="probabilities"
        for probability validation.

    metadata_mode : {"replace", "update"}
        Explicit metadata replaces interpretation by default. Update mode patches
        fields and merges note keys; carried pandas declarations remain complete.
    replace : bool
        Fill unlisted nodes with NaN instead of preserving existing values.

    Returns
    -------
    ToyTree
        A modified copy, or the original tree when inplace=True. Input table
        values and metadata are unchanged.

    Notes
    -----
    Rows with missing queries are skipped. Missing cells are explicit values.
    Unlisted nodes retain their values unless replace=True, which fills them
    with NaN. This differs from the historical full-column replacement default.

    See Also
    --------
    :meth:`~toytree.core.tree.ToyTree.get_node_data`,
    :meth:`~toytree.core.tree.ToyTree.set_node_data`.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(ntips=10)
    >>> data = pd.DataFrame({
    >>>    'trait1': np.arange(tree.nnodes),
    >>>    'trait2': np.random.randint(0, 100, tree.nnodes),
    >>> })
    >>> tree = tree.set_node_data_from_dataframe(data)
    >>> tree.get_node_data()
    """
    import pandas as pd

    if metadata_mode not in {"replace", "update"}:
        raise ToytreeError("metadata_mode must be 'replace' or 'update'.")

    # make a copy of input
    table = table.copy()

    # choose query source and feature columns
    if query_column is None:
        # Inferred behavior:
        # - non-RangeIndex: index contains queries; all columns are features.
        # - RangeIndex:
        #   - If table_headers were provided, assume first column is query
        #     (headerless table usage).
        #   - If first column label is a common query name, assume first
        #     column is query.
        #   - Otherwise use the index as query source.
        if not isinstance(table.index, pd.RangeIndex):
            query_series = pd.Series(table.index, index=table.index)
            feature_table = table.copy()
        else:
            first_col = table.columns[0]
            first_col_l = str(first_col).lower()
            infer_first_col_query = (table_headers is not None) or (
                first_col_l in {"query", "idx", "name"}
            )
            if infer_first_col_query:
                query_series = table.iloc[:, 0]
                feature_table = table.iloc[:, 1:].copy()
            else:
                query_series = pd.Series(table.index, index=table.index)
                feature_table = table.copy()
    elif query_column == "index":
        query_series = pd.Series(table.index, index=table.index)
        feature_table = table.copy()
    elif isinstance(query_column, Integral):
        qidx = int(query_column)
        query_series = table.iloc[:, qidx]
        feature_table = table.drop(columns=[table.columns[qidx]])
    else:
        query_series = table[query_column]
        feature_table = table.drop(columns=[query_column])

    original_columns = list(feature_table.columns)

    # assign user-provided feature names
    if table_headers is not None:
        if len(table_headers) != feature_table.shape[1]:
            raise ToytreeError(
                "table_headers length must match parsed feature columns "
                f"({len(table_headers)} != {feature_table.shape[1]})."
            )
        feature_table.columns = list(table_headers)

    # Stage every column before mutating the caller's tree, including when
    # inplace=True. This also validates tuple-valued probability cells.
    final_names = [str(key) for key in feature_table.columns]
    if len(set(final_names)) != len(final_names):
        raise ToytreeError("DataFrame destination feature names must be unique.")
    if metadata is not None:
        if not isinstance(metadata, MappingABC) or set(metadata) - set(final_names):
            raise ToytreeError("metadata keys must name destination feature columns.")
        if any(not isinstance(entry, MappingABC) for entry in metadata.values()):
            raise ToytreeError("Each feature metadata entry must be a mapping.")
    carried = table.attrs.get("feature_metadata", {})
    if not isinstance(carried, MappingABC):
        raise ToytreeError("feature_metadata must be a mapping.")
    staged = tree.copy()
    operations = []
    queries = list(query_series)
    for column_index, key in enumerate(feature_table.columns):
        mapping = {}
        for query, value in zip(queries, feature_table[key]):
            if is_missing_scalar(query):
                continue

            # keep integer-like queries as idx labels
            if isinstance(query, Integral) and not isinstance(query, bool):
                qval = int(query)
            else:
                qval = query

            # toytree regex convention: '~' prefix
            if isinstance(qval, str):
                if query_is_regex and not qval.startswith("~"):
                    qval = f"~{qval}"
            mapping[qval] = value
        column_metadata = metadata.get(str(key)) if metadata is not None else None
        if column_metadata is None:
            column_metadata = carried.get(original_columns[column_index])
        if column_metadata is None:
            column_metadata = metadata_from_data(table[original_columns[column_index]])
        if (
            isinstance(column_metadata, MappingABC)
            and column_metadata.get("type") == "categorical"
            and "state_labels" not in column_metadata
            and "state_labels" not in tree.feature_metadata.get(str(key), {})
        ):
            declaration = metadata_from_data(table[original_columns[column_index]])
            if declaration and "state_labels" in declaration:
                column_metadata = {
                    **column_metadata,
                    "state_labels": declaration["state_labels"],
                }
        operation = dict(
            feature=str(key),
            data=mapping,
            metadata=column_metadata,
            allow_unmatched_queries=allow_unmatched_queries,
            inplace=True,
            default=float("nan") if replace else None,
            metadata_mode=(
                metadata_mode
                if metadata is not None and str(key) in metadata
                else "replace"
            ),
        )
        staged.set_node_data(**operation)
        operations.append(operation)
    if inplace:
        from .load_data import commit_features

        return commit_features(tree, staged, final_names)
    return staged
