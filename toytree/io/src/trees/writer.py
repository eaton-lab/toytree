#!/usr/bin/env python

"""Write trees to Newick and NEXUS text formats."""

from __future__ import annotations

import math
import re
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from numbers import Integral
from os import PathLike
from pathlib import Path
from typing import Any

from toytree.core import Node, ToyTree
from toytree.core.apis import add_toytree_method
from toytree.utils.src.exceptions import ToytreeError

from ._text import quote_label

DISALLOWED_FEATURES = {"idx", "dist", "up", "children"}
SAFE_NEXUS_LABEL = re.compile(r"^[A-Za-z0-9_.-]+$")
STANDARD_SCALAR_FEATURES = frozenset({"idx", "name", "height", "dist", "support"})


@dataclass(frozen=True)
class _WriterConfig:
    """Store precomputed formatter and serialization settings."""

    dist_formatter: Callable[[float], str]
    label_formatter: Callable[[float], str]
    feature_formatter: Callable[[float], str]
    internal_labels: str | None
    node_features: tuple[str, ...]
    edge_features: tuple[str, ...]
    features_prefix: str
    features_delim: str
    features_assignment: str
    features_pack: str | None
    names_as_ints: bool
    label_suffixes: dict[int, str] | None
    reserved_text_tokens: tuple[str, ...]
    string_states: frozenset[str] = frozenset()
    typed_values: bool = False
    label_feature_only: bool = False
    emitted_features: set[str] | None = None
    checked_values: dict[str, list] | None = None
    typed_feature_formatter: Callable | None = None
    typed_label_formatter: Callable | None = None
    omit_numeric_features: bool = False
    omit_numeric_labels: bool = False


def _is_nan(value: float) -> bool:
    """Return True only for NaN numeric values."""
    try:
        return math.isnan(value)
    except (TypeError, ValueError):
        return False


def _raise_bad_formatter(param_name: str, formatting_str: str) -> None:
    """Raise a consistent formatting validation error."""
    raise ToytreeError(
        f"{param_name} is not a proper Python formatting string: {formatting_str!r}"
    )


def get_float_formatter(
    formatting_str: str | None,
    param_name: str,
) -> Callable[[float], str]:
    """Return a validated callable for float serialization."""
    if formatting_str == "auto":

        def automatic(value):
            if isinstance(value, Integral):
                return str(value)
            text = repr(float(value))
            return text[:-2] if text.endswith(".0") else text

        return automatic
    if formatting_str is None:

        def formatter(_: float) -> str:
            return ""

        return formatter

    try:
        if "%" in formatting_str:
            formatting_str % 1.0

            def formatter(value: float) -> str:
                return formatting_str % value

            return formatter
        if formatting_str.startswith("{"):
            formatting_str.format(1.0)

            def formatter(value: float) -> str:
                return formatting_str.format(value)

            return formatter
    except (IndexError, KeyError, TypeError, ValueError) as exc:
        raise ToytreeError(
            f"{param_name} is not a proper Python formatting string: "
            f"{formatting_str!r}"
        ) from exc

    _raise_bad_formatter(param_name, formatting_str)


def _raise_unsafe_feature_value(
    feature: str,
    value: str,
    token: str,
    hint: str | None = None,
) -> None:
    """Raise when a string metadata value would serialize ambiguously."""
    msg = (
        f"Cannot write feature {feature!r} value {value!r}; "
        f"it contains reserved metadata token {token!r}."
    )
    if hint:
        msg += f" {hint}"
    raise ToytreeError(msg)


def _is_standard_scalar_feature(feature: str) -> bool:
    """Return True for built-in scalar features that should not use pack logic."""
    return feature in STANDARD_SCALAR_FEATURES


def _normalize_text_feature_value(
    feature: str,
    value: str,
    config: _WriterConfig,
) -> str:
    """Validate one string metadata value for safe NHX serialization."""
    if not value:
        return ""
    for token in config.reserved_text_tokens:
        if token and token in value:
            _raise_unsafe_feature_value(feature, value, token)
    if (
        config.features_pack
        and (not _is_standard_scalar_feature(feature))
        and config.features_pack in value
    ):
        _raise_unsafe_feature_value(
            feature,
            value,
            config.features_pack,
            hint=(
                "Use features_pack=None to treat packed-looking values as raw "
                "strings, or choose a different features_pack symbol."
            ),
        )
    return value


def _serialize_feature_value(
    feature: str,
    value: Any,
    config: _WriterConfig,
) -> str:
    """Return one node feature value formatted for metadata output."""
    if config.typed_values:
        from ._values import encode

        is_label = feature == config.internal_labels and config.label_feature_only
        formatter = (
            config.typed_label_formatter if is_label else config.typed_feature_formatter
        )
        omit_numeric = (
            config.omit_numeric_labels if is_label else config.omit_numeric_features
        )
        # None formatting omits numeric values, but retains nonnumeric data.
        if (
            isinstance(value, (float, int))
            and not isinstance(value, bool)
            and omit_numeric
        ):
            return ""
        try:
            return encode(
                value,
                formatter,
                reserved_tokens=config.reserved_text_tokens,
                normalized_values=(
                    config.checked_values.get(feature)
                    if config.checked_values is not None
                    else None
                ),
            )
        except ToytreeError as exc:
            raise ToytreeError(
                f"Cannot serialize feature {feature!r}: {exc}. "
                "Convert the value to supported portable scalars or containers."
            ) from exc
    if isinstance(value, Integral) and not isinstance(value, bool):
        return config.feature_formatter(value)
    if feature in config.string_states and isinstance(value, str):
        text = _normalize_text_feature_value(feature, value, config)
        return "'" + text.replace("'", "''") + "'"
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes, bytearray)):
        packed_values: list[str] = []
        for item in value:
            if isinstance(item, Integral):
                packed_values.append(config.feature_formatter(item))
                continue
            try:
                fitem = float(item)
            except (TypeError, ValueError):
                sval = _normalize_text_feature_value(feature, str(item), config)
                if sval:
                    packed_values.append(sval)
            else:
                if not _is_nan(fitem):
                    packed_values.append(config.feature_formatter(fitem))
        if not packed_values:
            return ""
        if config.features_pack is None:
            raise ToytreeError(
                f"Cannot write list-like feature {feature!r} when "
                "features_pack=None. Set features_pack to a separator string."
            )
        return config.features_pack.join(packed_values)

    try:
        fval = float(value)
    except (TypeError, ValueError):
        return _normalize_text_feature_value(feature, str(value), config)

    if _is_nan(fval):
        return ""
    return config.feature_formatter(fval)


def _represented_builtin_before_encoding(
    node: Node, feature: str, value: Any, config: _WriterConfig
) -> bool:
    """Skip encoding native values already preserved by labels or defaults.

    Only exact builtin types qualify: subclasses and NumPy values must pass
    through the codec and its normalization validation. Explicit numeric
    formatting still uses the serialized-value comparison below.
    """
    if not config.typed_values or config.label_suffixes is not None:
        return False
    if feature == "name" and type(value) is str:
        # The codec rejected lone surrogates before touching a destination.
        # Retain that check for literal labels; ASCII is already valid UTF-8.
        if not value.isascii():
            value.encode("utf-8")
        return node.is_leaf() or config.internal_labels == "name" or value == ""
    if feature != "support" or type(value) is not float:
        return False
    is_label = config.internal_labels == "support" and config.label_feature_only
    omit_numeric = (
        config.omit_numeric_labels if is_label else config.omit_numeric_features
    )
    if omit_numeric:
        # An explicitly omitted numeric value must not become an emitted feature.
        return False
    if math.isnan(value):
        return True
    formatter = (
        config.typed_label_formatter if is_label else config.typed_feature_formatter
    )
    return (
        not node.is_leaf()
        and config.internal_labels == "support"
        and formatter is None
        and config.typed_label_formatter is None
        and not config.omit_numeric_labels
        and "support" not in config.string_states
        and math.isfinite(value)
    )


def _represented_builtin(
    node: Node, feature: str, serialized: str, config: _WriterConfig
) -> bool:
    """Whether a v2 built-in value is already exact in a label or a default.

    Compare the emitted feature value to the emitted label, not just the source:
    explicit feature and label formatters can intentionally disagree. Nondefault
    typed values always remain authoritative when a separate comment is needed.
    """
    if not config.typed_values or config.label_suffixes is not None:
        return False
    if feature == "name" and type(node.name) is str:
        return node.is_leaf() or config.internal_labels == "name" or node.name == ""
    if feature != "support" or type(node.support) is not float:
        return False
    if math.isnan(node.support):
        return True  # Every freshly parsed Node already has missing support.
    if node.is_leaf() or config.internal_labels != "support":
        return False
    try:
        value = float(serialized)
        label_value = float(_format_internal_label(node, config))
    except ValueError:
        return False
    # Infinity stays explicitly typed. Equal zeros also need equal signs.
    return (
        math.isfinite(value)
        and value == label_value
        and math.copysign(1.0, value) == math.copysign(1.0, label_value)
    )


def get_feature_string(
    node: Node,
    features: Sequence[str],
    config: _WriterConfig,
) -> str:
    """Return a bracketed metadata block for selected node features."""
    if not features:
        return ""

    pairs: list[str] = []
    for feature in features:
        if not hasattr(node, feature):
            continue
        value = getattr(node, feature)
        if value is None and not config.typed_values:
            continue
        if _represented_builtin_before_encoding(node, feature, value, config):
            # Labels/defaults still export this feature: retain and validate its
            # schema, even when no per-node comment needs to be encoded.
            if config.emitted_features is not None:
                config.emitted_features.add(feature)
            continue
        serialized = _serialize_feature_value(feature, value, config)
        if serialized:
            if config.emitted_features is not None:
                config.emitted_features.add(feature)
            if _represented_builtin(node, feature, serialized, config):
                continue
            pairs.append(f"{feature}{config.features_assignment}{serialized}")

    if not pairs:
        return ""
    return f"[{config.features_prefix}" f"{config.features_delim.join(pairs)}]"


def get_single_feature_label_suffixes(
    tree: ToyTree,
    feature: str,
    feature_formatter: Callable[[float], str],
) -> dict[int, str]:
    """Return a map of node idx to `{value}` label suffixes."""
    if feature not in tree.features:
        raise ToytreeError(f"Cannot write feature not present in tree: {feature!r}")

    suffixes: dict[int, str] = {}
    from toytree.data._src.metadata import is_missing_scalar

    for node in tree:
        value = getattr(node, feature, None)
        if is_missing_scalar(value) or (isinstance(value, str) and value == ""):
            continue
        try:
            fval = float(value)
        except (TypeError, ValueError):
            sval = str(value)
            if sval == "":
                raise ToytreeError(
                    f"write_single_feature={feature!r} cannot include empty values."
                )
        else:
            if _is_nan(fval):
                raise ToytreeError(
                    f"write_single_feature={feature!r} cannot include NaN values."
                )
            sval = feature_formatter(fval)
        suffixes[node.idx] = f"{{{sval}}}"
    return suffixes


def _format_dist(node: Node, config: _WriterConfig) -> str:
    """Return serialized edge-length text including its leading colon."""
    dist = config.dist_formatter(node.dist)
    return f":{dist}" if dist else ""


def _format_internal_label(node: Node, config: _WriterConfig) -> str:
    """Return serialized internal label text for one node."""
    if config.internal_labels is None:
        return ""

    value = getattr(node, config.internal_labels, None)
    if value is None:
        return ""
    if config.internal_labels in config.string_states:
        return "'" + str(value).replace("'", "''") + "'"
    if config.internal_labels == "name":
        return quote_label(value)
    if isinstance(value, Integral):
        return config.label_formatter(value)
    try:
        fval = float(value)
    except (TypeError, ValueError):
        return quote_label(value)
    if _is_nan(fval):
        return ""
    return config.label_formatter(fval)


def node_to_newick(
    node: Node,
    children: tuple[str, ...],
    config: _WriterConfig,
) -> str:
    """Return one subtree serialized to Newick text."""
    node_feature_str = get_feature_string(node, config.node_features, config)
    edge_feature_str = get_feature_string(node, config.edge_features, config)
    dist = _format_dist(node, config)
    internal = _format_internal_label(node, config)

    suffix = ""
    if config.label_suffixes is not None:
        suffix = config.label_suffixes.get(node.idx, "")
    if suffix:
        internal = f"{internal}{suffix}" if internal else suffix

    if node.is_leaf():
        label = str(node.idx) if config.names_as_ints else quote_label(node.name)
        if suffix:
            label = f"{label}{suffix}"
        if dist:
            return f"{label}{node_feature_str}{dist}{edge_feature_str}"
        return f"{label}{node_feature_str}"

    subtree = f"({','.join(children)})"
    if node.is_root():
        if node.dist or config.typed_values or (dist and edge_feature_str):
            return f"{subtree}{internal}{node_feature_str}{dist}{edge_feature_str}"
        return f"{subtree}{internal}{node_feature_str}"

    if dist:
        return f"{subtree}{internal}{node_feature_str}{dist}{edge_feature_str}"
    return f"{subtree}{internal}{node_feature_str}"


def tree_reduce(node: Node, config: _WriterConfig) -> str:
    """Return the serialized Newick subtree descending from one node."""
    reduced_children = tuple(tree_reduce(child, config) for child in node.children)
    return node_to_newick(node, reduced_children, config)


def _quote_nexus_name(name: str) -> str:
    """Return a NEXUS-safe translation label."""
    if SAFE_NEXUS_LABEL.fullmatch(name):
        return name
    return "'" + name.replace("'", "''") + "'"


def wrap_nexus(tree: ToyTree, newick: str) -> str:
    """Wrap one serialized Newick tree in a NEXUS trees block."""
    lines = ["#NEXUS", "begin trees;", "    translate"]
    for node in tree[: tree.ntips]:
        lines.append(f"        {node.idx} {_quote_nexus_name(str(node.name))},")
    lines.append("    ;")
    rooted = "R" if tree.is_rooted() else "U"
    lines.append(f"    tree 0 = [&{rooted}] {newick}")
    lines.append("end;")
    return "\n".join(lines)


def _normalize_features(features: str | Sequence[str] | None) -> tuple[str, ...]:
    """Return requested metadata features with order preserved."""
    if features is None:
        return ()
    requested = [features] if isinstance(features, str) else list(features)
    seen: set[str] = set()
    ordered: list[str] = []
    for feature in requested:
        if feature in DISALLOWED_FEATURES or feature in seen:
            continue
        seen.add(feature)
        ordered.append(feature)
    return tuple(ordered)


def _validate_internal_label_feature(
    tree: ToyTree,
    internal_labels: str | None,
) -> None:
    """Raise if a requested internal-label feature is absent everywhere."""
    if internal_labels is None:
        return
    internal_nodes = tuple(tree[tree.ntips :])
    if not internal_nodes:
        return
    if all(getattr(node, internal_labels, None) is None for node in internal_nodes):
        raise ToytreeError(
            f"internal_labels={internal_labels!r} is not present on any internal nodes."
        )


def _build_writer_config(
    tree: ToyTree,
    dist_formatter: str | None,
    internal_labels: str | None,
    internal_labels_formatter: str | None,
    features: str | Sequence[str] | None,
    features_prefix: str,
    features_delim: str,
    features_assignment: str,
    features_pack: str | None,
    features_formatter: str | None,
    nexus: bool,
    write_single_feature: str | None,
) -> _WriterConfig:
    """Return normalized settings and formatter callables for one write."""
    if features_pack in {features_delim, features_assignment}:
        raise ToytreeError(
            "features_pack cannot match features_delim or "
            f"features_assignment: {features_pack!r}"
        )

    ordered_features = _normalize_features(features)
    bad_features = set(ordered_features) - set(tree.features)
    if bad_features:
        raise ToytreeError(f"Cannot write features not present in tree: {bad_features}")

    _validate_internal_label_feature(tree, internal_labels)

    edge_feature_set = set(tree.edge_features)
    node_features = tuple(
        feature for feature in ordered_features if feature not in edge_feature_set
    )
    edge_features = tuple(
        feature for feature in ordered_features if feature in edge_feature_set
    )

    feature_formatter = get_float_formatter(features_formatter, "features_formatter")
    label_suffixes = None
    if write_single_feature is not None:
        label_suffixes = get_single_feature_label_suffixes(
            tree=tree,
            feature=write_single_feature,
            feature_formatter=feature_formatter,
        )

    reserved_text_tokens = tuple(
        token for token in (features_delim, features_assignment, "[", "]") if token
    )
    return _WriterConfig(
        dist_formatter=get_float_formatter(dist_formatter, "dist_formatter"),
        label_formatter=get_float_formatter(
            internal_labels_formatter,
            "internal_labels_formatter",
        ),
        feature_formatter=feature_formatter,
        internal_labels=internal_labels,
        node_features=node_features,
        edge_features=edge_features,
        features_prefix=features_prefix,
        features_delim=features_delim,
        features_assignment=features_assignment,
        features_pack=features_pack,
        names_as_ints=nexus,
        label_suffixes=label_suffixes,
        reserved_text_tokens=reserved_text_tokens,
    )


@add_toytree_method(ToyTree)
def write(
    tree: ToyTree,
    path: str | PathLike[str] | None = None,
    dist_formatter: str | None = "auto",
    internal_labels: str | None = "support",
    internal_labels_formatter: str | None = "auto",
    features: str | Sequence[str] | None = None,
    features_prefix: str = "&",
    features_delim: str = ",",
    features_assignment: str = "=",
    features_pack: str | None = "|",
    features_formatter: str | None = "auto",
    nexus: bool = False,
    write_single_feature: str | None = None,
    include_metadata: bool = False,
    **kwargs,
) -> str | None:
    """Write a tree to serialized Newick or NEXUS text.

    Parameters
    ----------
    tree : ToyTree
        Tree to serialize.
    path : str or os.PathLike[str] or None, default=None
        Destination file path. If omitted, the serialized text is
        returned instead of being written to disk.
    dist_formatter : str or None, default="auto"
        "auto" writes the shortest decimal that restores the same float.
        Explicit Python format strings can round branch lengths. Set to
        ``None`` to omit edge lengths.
    internal_labels : str or None, default="support"
        Feature written as internal-node labels. Set to ``None`` to
        suppress internal labels entirely.
    internal_labels_formatter : str or None, default="auto"
        Python formatting string used for numeric internal labels. If
        the selected label values are non-numeric, they are written as
        strings.
    features : str or sequence of str or None, default=None
        Additional node or edge features to write into bracketed NHX-like
        metadata blocks.
    features_prefix : str, default="&"
        Prefix placed at the start of each metadata block.
    features_delim : str, default=","
        Separator between metadata entries inside one block.
    features_assignment : str, default="="
        Separator between metadata keys and values.
    features_pack : str or None, default="|"
        Separator used to pack list-like feature values into one metadata
        value. Set to ``None`` to allow scalar strings containing the
        active pack token, while disallowing list-like metadata values.
    features_formatter : str or None, default="auto"
        Python formatting string used for numeric metadata values.
    nexus : bool, default=False
        If True, wrap the serialized tree in a NEXUS ``begin trees;``
        block. Ordinary output uses a tip translation table; schema-preserving
        output uses quoted literal labels so schemas refer to final identities.
    write_single_feature : str or None, default=None
        Append known feature values to node labels as ``{value}`` suffixes.
        The feature must exist on at least one node. Omit tags for absent
        attributes, None, NaN, pandas missing scalars, and empty strings;
        retain the node label and branch length. No empty ``{}`` is emitted.
        Zero and explicit labels such as ``"Unassigned"`` retain their tags.
        Missing-tag omission does not affect requested metadata comments.
    include_metadata : bool, default=False
        Preserve feature interpretation, ownership, and notes in a versioned
        root comment. Only serialized features receive schema entries. Notes
        must contain JSON-compatible values. Version 2 preserves supported
        scalar and container types, missing values, and feature ownership.
        The default "auto" format preserves floating-point values exactly.
        Labels and built-in defaults avoid redundant name/support comments;
        ambiguous values retain typed encoding. Explicit formats may intentionally
        round values. This metadata format is new and unreleased; current CLI
        tree outputs and figure snapshots use the same reader and writer.
    **kwargs
        Deprecated keyword arguments. Any provided keys are ignored after
        a warning is printed to stderr.

    Returns
    -------
    str or None
        Serialized tree text when ``path`` is None, otherwise None after
        the file is written successfully.

    Raises
    ------
    ToytreeError
        Raised if requested features are missing, metadata output would
        be ambiguous, formatting strings are invalid, ``write_single_feature``
        is incompatible with the other options, or the output file cannot
        be written.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.rtree.baltree(ntips=4)
    >>> tree = tree.set_node_data("name", {4: "A", 5: "B"})
    >>> tree = tree.set_node_data("support", {4: 100, 5: 90})
    >>> tree.write()
    '((r0:0.5,r1:0.5)100:0.5,(r2:0.5,r3:0.5)90:0.5);'
    >>> tree.write(dist_formatter=None, internal_labels=None)
    '((r0,r1),(r2,r3));'
    >>> tree = tree.set_node_data("state", default=7)
    >>> tree.write(write_single_feature="state")
    '((r0{7}:0.5,r1{7}:0.5)100{7}:0.5,(r2{7}:0.5,r3{7}:0.5)90{7}:0.5){7};'

    See Also
    --------
    toytree.tree
    toytree.mtree
    toytree.io.parse_newick_string
    """
    if not isinstance(include_metadata, bool):
        raise ToytreeError("include_metadata must be a bool.")
    if "feature_pack" in kwargs:
        raise ToytreeError(
            "feature_pack was renamed to features_pack. Update your write() call."
        )
    if kwargs:
        print(f"Deprecated args to write(): {list(kwargs)}. See docs.", file=sys.stderr)

    if write_single_feature is not None and nexus:
        raise ToytreeError("write_single_feature is not supported with nexus=True.")

    config = _build_writer_config(
        tree=tree,
        dist_formatter=dist_formatter,
        internal_labels=internal_labels,
        internal_labels_formatter=internal_labels_formatter,
        features=features,
        features_prefix=features_prefix,
        features_delim=features_delim,
        features_assignment=features_assignment,
        features_pack=features_pack,
        features_formatter=features_formatter,
        nexus=nexus and not include_metadata,
        write_single_feature=write_single_feature,
    )
    if include_metadata:
        from ._schema import encode_schema

        # Select built-ins independently of the internal label; per-node comments
        # are omitted only when a label or parser default already preserves them.
        selected = set(config.node_features) | set(config.edge_features) | {"name"}
        if internal_labels is not None:
            selected.add(internal_labels)
        if write_single_feature is not None:
            selected.add(write_single_feature)
        if config.edge_features and dist_formatter is None:
            raise ToytreeError(
                "Metadata-preserving edge output requires branch lengths."
            )
        omit_numeric_features = not config.feature_formatter(1.0)
        omit_numeric_labels = not config.label_formatter(1.0)
        config = replace(
            config,
            typed_values=True,
            typed_feature_formatter=(
                config.feature_formatter
                if features_formatter != "auto" and not omit_numeric_features
                else None
            ),
            typed_label_formatter=(
                config.label_formatter
                if internal_labels_formatter != "auto" and not omit_numeric_labels
                else None
            ),
            omit_numeric_features=omit_numeric_features,
            omit_numeric_labels=omit_numeric_labels,
            label_feature_only=internal_labels not in _normalize_features(features),
            node_features=tuple(sorted(selected - set(tree.edge_features))),
            edge_features=tuple(sorted(selected & set(tree.edge_features))),
        )
        # The direct path has a closed syntax and lossless numeric formatting.
        # Unusual keys, custom syntax, omissions and explicit formatting retain
        # the full parser audit. No state is cached on the mutable source tree.
        direct_validation = (
            dist_formatter == internal_labels_formatter == features_formatter == "auto"
            and internal_labels in (None, "name", "support")
            and write_single_feature is None
            and features_prefix == "&"
            and features_delim == ","
            and features_assignment == "="
            and all(
                re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", feature)
                and feature not in {"idx", "height", "dist", "up", "children"}
                for feature in selected
            )
        )
        metadata = tree.feature_metadata if direct_validation else {}
        checked_values = (
            {
                key: []
                for key, entry in metadata.items()
                if key in selected
                and isinstance(entry, dict)
                and "state_labels" in entry
            }
            if direct_validation
            else None
        )
        config = replace(config, emitted_features=set(), checked_values=checked_values)
        newick = tree_reduce(tree.treenode, config)
        emitted = config.emitted_features
        if dist_formatter is not None:
            emitted.add("dist")
        # This still validates the ORIGINAL schema and values: formatting or
        # normalization must never silently repair an invalid source tree.
        newick += encode_schema(tree, emitted, internal_labels, version=2) + ";"
        if direct_validation:
            from toytree.data._src.metadata.validation import validate_feature_values

            # Validate the encoded interpretation too. In particular, ndarray
            # subclasses may normalize differently (e.g. masked entries -> null).
            # These buffers contain only schema-constrained features, not Nodes.
            for feature, values in checked_values.items():
                if values:
                    validate_feature_values(values, metadata[feature])
        else:
            from .newick import parse_newick_string

            parse_newick_string(
                newick,
                feature_prefix=features_prefix,
                feature_delim=features_delim,
                feature_assignment=features_assignment,
                feature_unpack=features_pack,
                internal_labels=internal_labels,
            )
    else:
        newick = tree_reduce(tree.treenode, config) + ";"
    if nexus and include_metadata:
        # Literal labels let schema validation see their final identities.
        # A translation table would replace these labels only after parsing.
        treestr = "#NEXUS\nbegin trees;\n    tree 0 = " + newick + "\nend;"
    else:
        treestr = wrap_nexus(tree, newick) if nexus else newick

    if path is None:
        return treestr

    destination = Path(path).expanduser()
    try:
        destination.write_text(treestr, encoding="utf-8")
    except OSError as exc:
        raise ToytreeError(
            f"Could not write tree data to {destination!s}: {exc}"
        ) from exc
    return None
