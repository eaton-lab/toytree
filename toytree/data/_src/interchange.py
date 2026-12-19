"""Validated data conversion, indexed interchange, and table preparation.

The JSON document is generated, versioned data, not executable instructions.
Values come directly from node attributes to avoid pandas dtype coercion.
"""

import ast
import csv
import io
import json
import math
import re
import shlex
import sys
from pathlib import Path

from toytree.io.src.trees._values import pack, unpack
from toytree.utils import ToytreeError

DTYPES = {"auto", "str", "int", "float", "bool", "json"}
INTEGER = re.compile(r"-?(?:0|[1-9][0-9]*)\Z")
NUMBER = re.compile(
    r"[+-]?(?:0|[1-9][0-9]*)(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?\Z|[+-]?\.[0-9]+(?:[eE][+-]?[0-9]+)?\Z"
)
READ_ONLY = {"idx", "height"}
BUILTINS = {"idx", "height", "dist", "support", "name"}


def unique_object(pairs):
    """Reject duplicate keys instead of silently keeping the last JSON value."""
    result = {}
    for key, value in pairs:
        if key in result:
            raise ToytreeError(f"Duplicate JSON key: {key!r}")
        result[key] = value
    return result


def load_json(text):
    """Parse strict JSON; nonfinite numbers must use explicit typed records."""

    def invalid(value):
        raise ToytreeError(
            f"Nonfinite JSON literal {value}; use the typed value codec."
        )

    return json.loads(text, object_pairs_hook=unique_object, parse_constant=invalid)


def parse_value(text, dtype="auto"):
    """Parse explicit types, with conservative scalar/literal assignment inference."""
    if dtype not in DTYPES:
        raise ToytreeError(f"Unknown value dtype: {dtype}")
    if dtype == "str":
        return text
    if dtype == "json":
        return load_json(text)
    if dtype == "int":
        if not re.fullmatch(r"[+-]?[0-9]+", text):
            raise ToytreeError(f"Expected an integer, got {text!r}")
        return int(text)
    if dtype == "float":
        return float(text)
    if dtype == "bool":
        if text.lower() not in {"true", "false"}:
            raise ToytreeError(f"Expected true or false, got {text!r}")
        return text.lower() == "true"
    if INTEGER.fullmatch(text) and text != "-0":
        return int(text)
    if NUMBER.fullmatch(text):
        return float(text)
    # Keep existing literal assignment convenience, including tuples, but reject
    # types unsupported by portable transport before applying anything.
    try:
        value = ast.literal_eval(text)
    except (ValueError, SyntaxError):
        return text
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return text  # e.g. leading-zero strings, hexadecimal identifiers
    pack(value)
    return value


def infer_column(cells, dtype, missing):
    """Infer an entire column without pandas coercion or implicit NA tokens."""
    nonmissing = [value for value in cells if value not in missing]
    if dtype == "auto":
        if nonmissing and all(INTEGER.fullmatch(v) and v != "-0" for v in nonmissing):
            dtype = "int"
        elif nonmissing and all(NUMBER.fullmatch(v) for v in nonmissing):
            # A mixed integer/float column must not silently round large integers.
            dtype = (
                "float"
                if all(
                    not INTEGER.fullmatch(v)
                    or (math.isfinite(float(v)) and int(float(v)) == int(v))
                    for v in nonmissing
                )
                else "str"
            )
        else:
            dtype = "str"
    return [None if value in missing else parse_value(value, dtype) for value in cells]


def _name_index(tree):
    """Build one lookup for batches of literal-name queries."""
    result = {}
    for node in tree:
        result.setdefault(node.name, []).append(node)
    return result


def resolve_query(tree, query, *, allow_unmatched=False, name_index=None):
    """Resolve literal names, indices, and regex without numeric-name ambiguity."""
    try:
        token = query[4:] if query.startswith("idx:") else query
        if query.startswith("name:"):
            name = query[5:]
            nodes = (name_index if name_index is not None else _name_index(tree)).get(
                name, []
            )
        elif query.startswith("idx:") or re.fullmatch(r"-?[0-9]+", token):
            nodes = [tree[int(token)]]
        elif query.startswith("~"):
            nodes = tree.get_nodes(query)
        else:
            nodes = (name_index if name_index is not None else _name_index(tree)).get(
                query, []
            )
        if not nodes:
            raise ValueError(f"No nodes match {query!r}")
    except (ValueError, IndexError) as exc:
        if allow_unmatched and not query.startswith("idx:"):
            print(f"Warning: ignored unmatched query {query!r}", file=sys.stderr)
            return []
        raise ToytreeError(f"Invalid node query {query!r}: {exc}") from exc
    return sorted(nodes, key=lambda n: n.idx)


def resolve_targets(tree, queries, *, allow_unmatched=False):
    """Resolve each row once; columns reuse its selected indices."""
    seen, targets = set(), []
    name_index = _name_index(tree)
    for query in queries:
        if query in seen:
            raise ToytreeError(f"Duplicate node query: {query!r}")
        seen.add(query)
        targets.append(
            [
                node.idx
                for node in resolve_query(
                    tree, query, allow_unmatched=allow_unmatched, name_index=name_index
                )
            ]
        )
    return targets


def assign_targets(targets, values):
    """Check overlapping selections against this column's typed values."""
    mapping = {}
    for indices, value in zip(targets, values):
        for idx in indices:
            if idx in mapping and pack(mapping[idx]) != pack(value):
                raise ToytreeError(f"Conflicting assignments for node {idx}")
            mapping[idx] = value
    return mapping


def resolve_assignments(tree, pairs, *, allow_unmatched=False):
    """Reject duplicate selectors and contradictory direct node assignments."""
    pairs = list(pairs)
    return assign_targets(
        resolve_targets(tree, [q for q, _ in pairs], allow_unmatched=allow_unmatched),
        [value for _, value in pairs],
    )


def selected_nodes(tree, queries, tips_only=False):
    """Return the ordered intersection of query matches and optional tip selection."""
    name_index = _name_index(tree) if queries else None
    indices = (
        {n.idx for q in queries for n in resolve_query(tree, q, name_index=name_index)}
        if queries
        else set(range(tree.nnodes))
    )
    return [n for n in tree if n.idx in indices and (not tips_only or n.is_leaf())]


def valid_feature(feature, *, writable=False):
    """Protect structural properties and methods from CLI feature assignments."""
    if not isinstance(feature, str) or not feature or feature.startswith("_"):
        raise ToytreeError(f"Invalid feature name: {feature!r}")
    from toytree.core.node import Node

    if feature not in BUILTINS and hasattr(Node, feature):
        raise ToytreeError(
            f"Cannot use reserved node attribute {feature!r} as a feature"
        )
    if writable and feature in READ_ONLY:
        raise ToytreeError(f"Cannot assign read-only feature {feature!r}")


def selected_features(tree, features):
    """Validate selection while retaining declared features with no observations."""
    features = list(
        dict.fromkeys([*tree.features, *tree.feature_metadata])
        if features is None
        else features
    )
    if len(set(features)) != len(features):
        raise ToytreeError("Feature selection must not contain duplicates")
    for feature in features:
        valid_feature(feature)
        if feature not in tree.features and feature not in tree.feature_metadata:
            raise ToytreeError(f"Unknown feature: {feature}")
    return features


def identity(tree):
    """Identify ordered topology and names independently of values and distances."""
    return [
        {"idx": n.idx, "name": n.name, "children": [c.idx for c in n.children]}
        for n in tree
    ]


def export_record(tree, nodes, features, metadata_only=False):
    """Generate a version 1 node-data document without pandas conversion.

    ``tree`` records every node's index, name, and ordered children. ``features``
    records column order and ``metadata`` contains a packed mapping per feature.
    Each selected row in ``nodes`` contains an index and a mapping of present
    feature values, encoded with the Newick v2 value codec. Omitted feature keys
    mean absent attributes; ["null"] means explicit null. Omitted rows are not
    edited on import. Metadata mode contains no rows. idx and height are context
    only and are never assigned by an importer.
    """
    from toytree import __version__

    metadata = tree.feature_metadata
    return {
        "kind": "toytree.node-data",
        "schema_version": 1,
        "toytree_version": __version__,
        "tree": identity(tree),
        "mode": "metadata" if metadata_only else "values",
        "features": features,
        "metadata": {f: pack(metadata.get(f, {})) for f in features},
        "nodes": []
        if metadata_only
        else [
            {
                "idx": n.idx,
                "values": {f: pack(getattr(n, f)) for f in features if hasattr(n, f)},
            }
            for n in nodes
        ],
    }


def import_record(tree, record):
    """Validate the entire document before applying edits to a private tree."""
    from toytree.data._src.metadata import restore_metadata, validate_metadata

    keys = {
        "kind",
        "schema_version",
        "toytree_version",
        "tree",
        "mode",
        "features",
        "metadata",
        "nodes",
    }
    if not isinstance(record, dict) or set(record) != keys:
        raise ToytreeError("Malformed node-data document")
    if (
        record["kind"] != "toytree.node-data"
        or type(record["schema_version"]) is not int
        or record["schema_version"] != 1
    ):
        raise ToytreeError("Unsupported node-data kind or schema version")
    if record["mode"] not in {"values", "metadata"} or not isinstance(
        record["toytree_version"], str
    ):
        raise ToytreeError("Malformed node-data mode or creating version")
    # Compare canonical JSON as well as shape to distinguish bool from integer IDs.
    if json.dumps(record["tree"], sort_keys=True) != json.dumps(
        identity(tree), sort_keys=True
    ):
        raise ToytreeError("Node-data topology or names do not match the input tree")
    features = record["features"]
    if (
        not isinstance(features, list)
        or any(not isinstance(f, str) for f in features)
        or len(set(features)) != len(features)
    ):
        raise ToytreeError("Malformed node-data feature selection")
    for f in features:
        valid_feature(f)
    if not isinstance(record["metadata"], dict) or set(record["metadata"]) != set(
        features
    ):
        raise ToytreeError("Metadata must describe each selected feature exactly once")
    metadata = {f: validate_metadata(unpack(record["metadata"][f])) for f in features}
    rows = record["nodes"]
    if not isinstance(rows, list) or (record["mode"] == "metadata" and rows):
        raise ToytreeError("Malformed node-data rows")
    decoded, seen = [], set()
    for row in rows:
        if not isinstance(row, dict) or set(row) != {"idx", "values"}:
            raise ToytreeError("Malformed node-data row")
        idx, values = row["idx"], row["values"]
        if type(idx) is not int or not 0 <= idx < tree.nnodes or idx in seen:
            raise ToytreeError("Invalid or duplicate node index")
        if not isinstance(values, dict) or set(values) - set(features):
            raise ToytreeError("Unexpected node-data feature values")
        seen.add(idx)
        decoded.append((idx, {f: unpack(v) for f, v in values.items()}))
    result = tree.copy()
    for f in features:
        if f in READ_ONLY:
            if metadata[f] != tree.feature_metadata.get(f, {}):
                raise ToytreeError(f"Cannot modify metadata of read-only feature {f}")
            continue
        mapping = {}
        for idx, values in decoded:
            if f in values:
                mapping[idx] = values[f]
            elif f in BUILTINS:
                raise ToytreeError(f"Cannot remove built-in feature {f}")
            elif hasattr(result[idx], f):
                delattr(result[idx], f)
        # Keep old interpretation for the setter's partial posterior reorder guard.
        # Explicit ownership prevents the public patch default retaining old ownership.
        entered = {
            **metadata[f],
            "association": metadata[f].get(
                "association", "edge" if f in {"dist", "support"} else "node"
            ),
        }
        result.set_node_data(f, mapping, metadata=entered, inplace=True)
    combined = result.feature_metadata
    for f in features:
        if metadata[f]:
            combined[f] = metadata[f]
        else:
            combined.pop(f, None)
    restore_metadata(result, combined)
    return result


def read_text(path):
    """Read a data file or the sole selected stdin stream."""
    if hasattr(path, "read"):
        text = path.read()
        return text.decode("utf-8") if isinstance(text, bytes) else text
    return Path(path).read_text(encoding="utf-8")


def prepare_table_options(
    separator, query_column=None, headers=None, column_dtypes=None
):
    """Validate table instructions before reading cells; return normalized options."""
    from numbers import Integral

    if not isinstance(separator, str):
        raise ToytreeError("separator must be one character or 'whitespace'")
    separator = {r"\t": "\t", r"\s+": "whitespace", " ": "whitespace"}.get(
        separator, separator
    )
    if separator != "whitespace" and (len(separator) != 1 or separator in "\r\n\0"):
        raise ToytreeError("separator must be one character or 'whitespace'")
    if query_column is not None and (
        isinstance(query_column, bool)
        or not isinstance(query_column, (str, Integral))
        or isinstance(query_column, Integral)
        and query_column < 0
        or isinstance(query_column, str)
        and not query_column
    ):
        raise ToytreeError("query column must be a nonnegative index or column name")
    if headers:
        if (
            isinstance(headers, str)
            or any(not isinstance(name, str) for name in headers)
            or len(set(headers)) != len(headers)
        ):
            raise ToytreeError("Table feature headers must be unique")
        for feature in headers:
            valid_feature(feature, writable=True)
    dtypes = {}
    items = (
        list(column_dtypes.items())
        if isinstance(column_dtypes, dict)
        else column_dtypes or []
    )
    for item in items:
        if isinstance(column_dtypes, dict):
            name, dtype = item
        else:
            if not isinstance(item, str) or "=" not in item:
                raise ToytreeError(f"Invalid --column-dtype: {item}")
            name, dtype = item.split("=", 1)
        if (
            not isinstance(name, str)
            or not name
            or name in dtypes
            or not isinstance(dtype, str)
            or dtype not in DTYPES
        ):
            raise ToytreeError(f"Invalid or duplicate --column-dtype: {item}")
        valid_feature(name, writable=True)
        dtypes[name] = dtype
    return separator, dtypes


def table_operations(
    tree,
    source,
    *,
    separator="\t",
    query_column=None,
    headers=None,
    column_dtypes=None,
    missing=None,
    replace=False,
    query_regex=False,
    allow_unmatched=False,
):
    """Read literal cells and return validated per-feature update mappings."""
    separator, dtypes = prepare_table_options(
        separator, query_column, headers, column_dtypes
    )
    text = read_text(source)
    if separator == "whitespace":
        rows = [shlex.split(line) for line in text.splitlines() if line.strip()]
    elif len(separator) == 1:
        rows = list(csv.reader(io.StringIO(text), delimiter=separator, strict=True))
        rows = [row for row in rows if row]
    else:
        raise ToytreeError("--table-sep must be one character or 'whitespace'")
    if not rows:
        raise ToytreeError("Table is empty")
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        raise ToytreeError("Table rows have inconsistent column counts")
    requested_headers = headers
    if requested_headers:
        headers = None
    else:
        headers = rows.pop(0)
        if len(set(headers)) != len(headers):
            raise ToytreeError("Duplicate table column names")
    query_col = query_column
    if query_col is None:
        query_col = (
            0
            if headers is None or headers[0].lower() in {"name", "idx", "query"}
            else "index"
        )
    if isinstance(query_col, str) and query_col != "index":
        if headers is None or query_col not in headers:
            raise ToytreeError(f"Unknown query column: {query_col}")
        query_col = headers.index(query_col)
    if query_col != "index" and not 0 <= query_col < width:
        raise ToytreeError("Table query column is out of range")
    columns = [i for i in range(width) if i != query_col]
    names = requested_headers or [headers[i] for i in columns]
    if len(names) != len(columns) or len(set(names)) != len(names):
        raise ToytreeError(
            "Table feature headers must be unique and match feature columns"
        )
    unknown_dtypes = set(dtypes) - set(names)
    if unknown_dtypes:
        raise ToytreeError(f"Unknown --column-dtype columns: {sorted(unknown_dtypes)}")
    queries = []
    for idx, row in enumerate(rows):
        query = str(idx) if query_col == "index" else row[query_col]
        if not query:
            raise ToytreeError(f"Empty node query in table row {idx + 1}")
        if query_regex:
            query = query if query.startswith("~") else "~" + query
        elif headers and query_col != "index" and headers[query_col].lower() == "name":
            query = "name:" + query
        queries.append(query)
    missing = set(missing if missing is not None else [""])
    targets = resolve_targets(tree, queries, allow_unmatched=allow_unmatched)
    operations = []
    for name, col in zip(names, columns):
        valid_feature(name, writable=True)
        values = infer_column(
            [row[col] for row in rows], dtypes.get(name, "auto"), missing
        )
        mapping = assign_targets(targets, values)
        if replace:
            mapping = {n.idx: mapping.get(n.idx, float("nan")) for n in tree}
        operations.append((name, mapping))
    return operations
