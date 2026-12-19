#!/usr/bin/env python

"""Shared tree transport helpers for CLI commands."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import TYPE_CHECKING, Any

from toytree.utils import ToytreeError

if TYPE_CHECKING:
    from toytree.core.multitree import MultiTree
    from toytree.core.tree import ToyTree


def resolve_input_arg(input_arg: str | None) -> str:
    """Return explicit input arg or infer stdin marker for piped input.

    Raises
    ------
    ToytreeError
        If no explicit input is provided and stdin is not piped.
    """
    if input_arg is not None:
        return input_arg
    if sys.stdin.isatty():
        raise ToytreeError(
            "no input tree provided; use -i PATH or pipe tree data to stdin."
        )
    return "-"


def _looks_like_inline_tree_text(value: str) -> bool:
    """Return True when input string appears to be inline Newick/Nexus text."""
    text = value.strip()
    return bool(text) and text[0] in ("(", "[", "#")


def _select_tree_index(
    tree: "ToyTree | MultiTree",
    tree_index: int | None,
) -> "ToyTree":
    """Return one tree, optionally selecting from a parsed ``MultiTree``."""
    from toytree.core.multitree import MultiTree
    from toytree.io.src.trees.parse import _warn_multiple_trees

    if isinstance(tree, MultiTree):
        if tree_index is None:
            _warn_multiple_trees(tree.ntrees)
            return tree[0]
        if tree_index < 0 or tree_index >= tree.ntrees:
            raise ToytreeError(
                f"--index {tree_index} is out of range for input containing "
                f"{tree.ntrees} trees."
            )
        return tree[tree_index]

    if tree_index in (None, 0):
        return tree

    raise ToytreeError(
        f"--index {tree_index} is invalid for input containing a single tree."
    )


def _parse_tree_from_bytes(
    data: bytes,
    internal_labels: str | None = None,
    feature_prefix: str = "&",
    feature_delim: str = ",",
    feature_assignment: str = "=",
    feature_unpack: str = "|",
) -> "ToyTree | MultiTree":
    """Parse UTF-8 Newick/NEXUS without loading native Python objects."""
    from toytree.io.src.trees.parse import parse_tree_object

    if data.startswith(b"TOYTREE_BIN_"):
        raise ToytreeError(
            "Binary CLI tree transport has been removed. Regenerate this input "
            "as metadata-preserving Newick; remove -b/--binary-out from producers."
        )
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ToytreeError("Tree input must be UTF-8 Newick or NEXUS text.") from exc
    return parse_tree_object(
        text,
        internal_labels=internal_labels,
        feature_prefix=feature_prefix,
        feature_delim=feature_delim,
        feature_assignment=feature_assignment,
        feature_unpack=feature_unpack,
    )


def read_tree_auto(
    input_arg: str,
    internal_labels: str | None = None,
    feature_prefix: str = "&",
    feature_delim: str = ",",
    feature_assignment: str = "=",
    feature_unpack: str = "|",
    tree_index: int | None = None,
    input_bytes: bytes | None = None,
) -> "ToyTree":
    """Read Newick or NEXUS from CLI paths, URLs, inline text, or stdin."""
    from toytree.io.src.trees.parse import parse_tree_object

    stripped = input_arg.strip()

    if input_bytes is not None or input_arg == "-":
        data = input_bytes if input_bytes is not None else sys.stdin.buffer.read()
        if not data:
            raise ToytreeError("no data received on stdin.")
        parsed = _parse_tree_from_bytes(
            data,
            internal_labels=internal_labels,
            feature_prefix=feature_prefix,
            feature_delim=feature_delim,
            feature_assignment=feature_assignment,
            feature_unpack=feature_unpack,
        )
        return _select_tree_index(parsed, tree_index)

    if _looks_like_inline_tree_text(stripped):
        parsed = parse_tree_object(
            input_arg,
            internal_labels=internal_labels,
            feature_prefix=feature_prefix,
            feature_delim=feature_delim,
            feature_assignment=feature_assignment,
            feature_unpack=feature_unpack,
        )
        return _select_tree_index(parsed, tree_index)

    if stripped.startswith(("http://", "https://")):
        parsed = parse_tree_object(
            input_arg,
            internal_labels=internal_labels,
            feature_prefix=feature_prefix,
            feature_delim=feature_delim,
            feature_assignment=feature_assignment,
            feature_unpack=feature_unpack,
        )
        return _select_tree_index(parsed, tree_index)

    path = Path(input_arg)
    if path.exists():
        data = path.read_bytes()
        parsed = _parse_tree_from_bytes(
            data,
            internal_labels=internal_labels,
            feature_prefix=feature_prefix,
            feature_delim=feature_delim,
            feature_assignment=feature_assignment,
            feature_unpack=feature_unpack,
        )
        return _select_tree_index(parsed, tree_index)

    parsed = parse_tree_object(
        input_arg,
        internal_labels=internal_labels,
        feature_prefix=feature_prefix,
        feature_delim=feature_delim,
        feature_assignment=feature_assignment,
        feature_unpack=feature_unpack,
    )
    return _select_tree_index(parsed, tree_index)


def write_tree_output(
    tree: "ToyTree",
    output: str | Path | None,
    *,
    features: set[str] | None = None,
    newick_write_kwargs: dict[str, Any] | None = None,
) -> None:
    """Serialize supported data completely before atomic CLI file publication.

    ``io`` explicitly selects its export policy. Other callers preserve all
    supported features. ``None`` and ``-`` select stdout.
    """
    if str(output) == "-":
        output = None
    kwargs = dict(newick_write_kwargs or {})
    kwargs.setdefault("include_metadata", True)
    if kwargs["include_metadata"] and features is None:
        features = set(tree.features) - {"idx", "height"}
    from toytree.io.src.trees.writer import write as write_newick

    newick = write_newick(tree, None, features=features, **kwargs)
    from ._publication import publish

    publish(newick + "\n", output)
