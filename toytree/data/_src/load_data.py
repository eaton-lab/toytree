"""Load portable node data using the same validation as the CLI."""

from copy import deepcopy
from pathlib import Path

from toytree.core.apis import add_toytree_method
from toytree.core.tree import ToyTree
from toytree.utils import ToytreeError


def commit_features(tree, staged, features):
    """Publish validated feature changes while preserving original Node objects.

    Copy every value before assignment, so even a failing object copy cannot
    leave a partially published update. Structural pointers are never copied.
    """
    attributes = {
        f"_{f}" if f in {"name", "dist", "support", "height"} else f
        for f in features
        if f != "idx"
    }
    if "height" in features:
        attributes.add("_dist")
    changes = [
        (
            node,
            {
                key: deepcopy(getattr(staged[node.idx], key))
                for key in attributes
                if hasattr(staged[node.idx], key)
            },
        )
        for node in tree
    ]
    metadata = staged.feature_metadata
    for node, values in changes:
        for key in attributes:
            if key in values:
                setattr(node, key, values[key])
            elif hasattr(node, key):
                delattr(node, key)
    tree._feature_metadata = metadata
    if attributes & {"_dist", "_height"}:
        tree._update()
    return tree


def apply_operations(tree, operations, *, inplace=False):
    """Validate all columns on an independent tree before publishing any."""
    staged = tree.copy()
    operations = list(operations)
    for operation in operations:
        staged.set_node_data(**operation, inplace=True)
    if inplace:
        return commit_features(tree, staged, [op["feature"] for op in operations])
    return staged


@add_toytree_method(ToyTree)
def load_data(
    tree,
    source,
    *,
    format="auto",
    separator=None,
    query_column=None,
    headers=None,
    column_dtypes=None,
    missing=None,
    replace=False,
    allow_unmatched=False,
    inplace=False,
):
    r"""Load a table or generated node-data JSON and return an updated tree.

    Parameters
    ----------
    source : path or readable file-like object
        Data to load onto this tree. File-like objects require explicit format.
    format : {"auto", "table", "csv", "tsv", "json"}
        Auto recognizes .csv, .tsv and .json suffixes. Other paths require an
        explicit format. JSON must be a generated toytree.node-data record with
        matching ordered topology and names; it is never executable code.
    separator : str or None
        Literal table separator, or 'whitespace'. Defaults to comma for CSV,
        otherwise tab. Quoted delimiters and empty cells are respected.
    query_column : int, str or None
        Column position/name, 'index' for row indices, or infer from a leading
        name/idx/query column. Name columns match literally; query columns accept
        idx:, name:, and ~regex selectors. Bare integers select node indices.
    headers : sequence of str or None
        Feature names for a headerless table, excluding the query column.
    column_dtypes : mapping or sequence of feature=dtype
        Column parsing dtypes: auto, str, int, float, bool, json. Conservative
        inference preserves leading zeros and literal NA strings.
    missing : sequence of str or None
        Missing tokens; defaults to the empty cell. Matching cells become None.
    replace : bool
        Fill unlisted nodes with NaN instead of preserving existing attributes.
    allow_unmatched : bool
        Skip unmatched table selectors and report each once on stderr.
    inplace : bool
        Publish changes to this tree after complete validation. Default returns
        an independent tree. Existing Node identities are preserved inplace.

    Notes
    -----
    Table settings are rejected for JSON. JSON restores selected records and
    metadata exactly, including absence versus null; table imports retain existing
    metadata and validate the resulting values against it.

    Examples
    --------
    Read TSV values with explicit representation dtypes, then declare their
    scientific interpretation. ``habitat_probs`` cells contain JSON arrays;
    their components below are forest and grassland probabilities, in that order.
    String parsing preserves identifiers such as ``"001"``. Ordinary numeric
    measurements such as mass need no interpretation declaration.

    >>> import io
    >>> import toytree
    >>> traits = io.StringIO(
    ...     "name\tmass\tsample_id\thabitat\thabitat_probs\n"
    ...     "a\t1.5\t001\tforest\t[0.9, 0.1]\n"
    ...     "b\t2.0\t002\tgrassland\t[0.2, 0.8]\n"
    ... )
    >>> tree = toytree.tree("(a:1,b:1);")
    >>> tree = tree.load_data(
    ...     traits, format="tsv",
    ...     column_dtypes={"mass": "float", "sample_id": "str",
    ...                    "habitat": "str", "habitat_probs": "json"},
    ... )
    >>> tree = tree.set_node_data(
    ...     "habitat", metadata={"type": "categorical",
    ...                          "state_labels": ("forest", "grassland")},
    ...     metadata_mode="update",
    ... )
    >>> tree = tree.set_node_data(
    ...     "habitat_probs", metadata={"type": "probabilities",
    ...                                "state_labels": ("forest", "grassland")},
    ...     metadata_mode="update",
    ... )
    >>> tree[0].mass, tree[0].sample_id, tree[0].habitat_probs
    (1.5, '001', [0.9, 0.1])

    Inspect declarations with ``tree.get_node_data(view="metadata")`` and
    probability components with ``tree.get_node_data("habitat_probs", view="long")``.
    """
    from .interchange import import_record, load_json, read_text, table_operations

    if format == "auto":
        suffix = "" if hasattr(source, "read") else Path(source).suffix.lower()
        format = {".csv": "csv", ".tsv": "tsv", ".json": "json"}.get(suffix)
        if format is None:
            raise ToytreeError(
                "Specify format for file-like inputs or unknown suffixes."
            )
    if format not in {"table", "csv", "tsv", "json"}:
        raise ToytreeError("format must be auto, table, csv, tsv, or json.")
    if format == "json":
        if (
            any(
                v is not None
                for v in (separator, query_column, headers, column_dtypes, missing)
            )
            or replace
            or allow_unmatched
        ):
            raise ToytreeError("Table options cannot be used with JSON records.")
        record = load_json(read_text(source))
        staged = import_record(tree, record)
        return (
            commit_features(
                tree,
                staged,
                [f for f in record["features"] if f not in {"idx", "height"}],
            )
            if inplace
            else staged
        )
    operations = table_operations(
        tree,
        source,
        separator=separator
        if separator is not None
        else ("," if format == "csv" else "\t"),
        query_column=query_column,
        headers=headers,
        column_dtypes=column_dtypes,
        missing=missing,
        replace=replace,
        allow_unmatched=allow_unmatched,
    )
    return apply_operations(
        tree, [dict(feature=f, data=m) for f, m in operations], inplace=inplace
    )
