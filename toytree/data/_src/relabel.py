#!/usr/bin/env python

"""Method to relabel node name features on a ToyTree."""

from __future__ import annotations

import csv
import re
import sys
from collections.abc import Mapping as MappingABC
from numbers import Integral
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence, TypeVar, Union

from toytree import Node, ToyTree
from toytree.core.apis import add_toytree_method
from toytree.utils import ToytreeError

Query = TypeVar("Query", int, str, Node)


def _normalize_queries(queries):
    """Return queries as list-like for get_nodes unpacking."""
    if queries is None:
        return None
    if isinstance(queries, (str, int, Node)):
        return [queries]
    try:
        return list(queries)
    except TypeError:
        return [queries]


def _normalize_delim_idxs(delim_idxs):
    """Return delimiter index selector as a list of ints."""
    if delim_idxs is None:
        return None
    values = [delim_idxs] if isinstance(delim_idxs, Integral) else list(delim_idxs)
    if not values or any(
        isinstance(i, bool) or not isinstance(i, Integral) for i in values
    ):
        raise ToytreeError("delim_idxs must contain integer indices.")
    return [int(i) for i in values]


def _load_imap_file(path: str | Path) -> dict[str, str]:
    """Load tab-delimited tip-name mappings from file."""
    path = Path(path).expanduser()
    mapping: dict[str, str] = {}
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t", strict=True)
            for parts in reader:
                if (
                    not parts
                    or (len(parts) == 1 and not parts[0].strip())
                    or parts[0].lstrip().startswith("#")
                ):
                    continue
                if len(parts) < 2:
                    raise ToytreeError(
                        "imap file must have at least two tab-delimited "
                        f"columns on line {reader.line_num}."
                    )
                if parts[0] in mapping:
                    raise ToytreeError(
                        f"Duplicate imap selector {parts[0]!r} "
                        f"on line {reader.line_num}."
                    )
                mapping[parts[0]] = parts[1]
    except (OSError, csv.Error) as exc:
        raise ToytreeError(f"could not read imap file '{path}': {exc}") from exc
    if not mapping:
        raise ToytreeError("imap file did not contain any usable selector/name rows.")
    return mapping


def _coerce_imap_mapping(
    imap: Mapping[str, Any] | str | Path | None,
) -> dict[str, Any]:
    """Return imap as a selector->replacement mapping."""
    if imap is None:
        return {}
    if isinstance(imap, MappingABC):
        raw = dict(imap)
    elif isinstance(imap, (str, Path)):
        raw = _load_imap_file(imap)
    else:
        raise ToytreeError("imap must be a mapping, file path string, Path, or None.")

    mapping: dict[str, Any] = {}
    for key, value in raw.items():
        if not isinstance(key, str):
            raise ToytreeError("imap selectors must be strings.")
        mapping[key] = value
    return mapping


def _match_tip_selector(tree: ToyTree, selector: str) -> list[Node]:
    """Return tip Nodes matched by one exact-name or regex selector."""
    nodes = list(tree[: tree.ntips])
    if selector.startswith("idx:") or re.fullmatch(r"-?[0-9]+", selector):
        from toytree.data._src.interchange import resolve_query

        matches = resolve_query(tree, selector)
        if any(not n.is_leaf() for n in matches):
            raise ToytreeError("imap indices must select tips.")
        return matches
    if selector.startswith("name:"):
        return [node for node in nodes if node.name == selector[5:]]
    if selector.startswith("~"):
        try:
            regex = re.compile(selector[1:])
        except re.error as exc:
            msg = f"invalid regex query '{selector}' raised re.error:\n{exc}"
            raise ToytreeError(msg) from exc
        return [node for node in nodes if regex.search(node.name)]
    return [node for node in nodes if node.name == selector]


def _resolve_tip_imap(
    tree: ToyTree,
    imap: Mapping[str, Any] | str | Path | None,
    allow_unmatched: bool,
) -> dict[Node, Any]:
    """Resolve imap selectors to uniquely matched tip Nodes."""
    mapping = _coerce_imap_mapping(imap)
    resolved: dict[Node, Any] = {}
    selectors: dict[Node, str] = {}
    for selector, value in mapping.items():
        matches = _match_tip_selector(tree, selector)
        if not matches:
            if not allow_unmatched:
                raise ToytreeError(
                    f"imap selector {selector!r} did not match any tip names."
                )
            print(
                f"WARNING: imap selector '{selector}' did not match any tip names.",
                file=sys.stderr,
            )
            continue
        if len(matches) > 1:
            names = ", ".join(node.name for node in matches)
            raise ToytreeError(
                f"imap selector '{selector}' matched multiple tips: {names}."
            )
        node = matches[0]
        if node in resolved:
            raise ToytreeError(
                "imap selectors "
                f"'{selectors[node]}' and '{selector}' both matched tip '{node.name}'."
            )
        resolved[node] = value
        selectors[node] = selector
    return resolved


@add_toytree_method(ToyTree)
def relabel(
    tree: ToyTree,
    queries: Union[Query, Sequence[Query], None] = None,
    fn: Callable[[str], str] | None = None,
    imap: Mapping[str, Any] | str | Path | None = None,
    delim: str | None = None,
    delim_idxs: int | Sequence[int] | None = None,
    delim_join: str = "_",
    italic: bool = False,
    bold: bool = False,
    tips_only: bool = True,
    inplace: bool = False,
    *,
    allow_unmatched: bool = True,
    strict: bool = False,
    require_unique: bool = False,
) -> ToyTree:
    """Relabel node ``name`` features for all or a subset of nodes.

    Parameters
    ----------
    queries: Query | Sequence[Query] | None
        Optional node selectors (idx, name, regex query, or Node). If
        None then all nodes are considered, and then optionally filtered
        by ``tips_only``.
    fn: Callable[[str], str] | None
        Optional callable transform applied to each selected name after
        delimiter processing.
    imap: Mapping[str, Any] | str | Path | None
        Optional tip-name remapping entered as a selector->replacement
        mapping or as a tab-delimited file path. Selectors target
        current tip names only, and strings prefixed with ``~`` are
        treated as regex queries that must still match exactly one tip.
    delim: str | None
        Optional delimiter used to split names before selecting parts.
    delim_idxs: int | Sequence[int] | None
        Optional index or indices to select from split parts. Missing
        indices are skipped.
    delim_join: str
        Join string used to combine selected split parts.
    italic: bool
        If True wrap each non-empty relabeled name in ``<i>...</i>``
        unless italic tags already exist in the name.
    bold: bool
        If True wrap each non-empty relabeled name in ``<b>...</b>``
        unless bold tags already exist in the name.
    tips_only: bool
        If True only tip node names are relabeled.
    inplace: bool
        If True mutate the input tree; otherwise return a modified copy.

    allow_unmatched: bool
        Warn and skip unmatched mapping selectors (Python default: True).
    strict: bool
        Reject missing delimiter parts and empty replacement names. False
        retains the historical skip behavior; the CLI uses True.
    require_unique: bool
        Require unique tip names across the complete resulting tree.

    Notes
    -----
    Empty node names are skipped and left unchanged. When ``imap`` is
    provided its replacements are resolved against current tip names
    before any transforms, then applied afterward as the final override
    on matched tips within the selected scope. Mapping keys accept literal
    names, name:, idx:, bare integer indices, and ~regex; each must match
    exactly one tip. Use name: for numeric names. TSV files have no header;
    quoted fields are supported and columns after the second are ignored.
    All replacements and name metadata are validated before assignment,
    including for inplace=True. Topology, order, lengths, and unrelated
    attributes are unchanged. Formatting tags are stored in the names.
    """
    if fn is not None and not callable(fn):
        raise ToytreeError("fn must be callable or None.")

    for key, value in {
        "italic": italic,
        "bold": bold,
        "tips_only": tips_only,
        "inplace": inplace,
        "strict": strict,
        "allow_unmatched": allow_unmatched,
        "require_unique": require_unique,
    }.items():
        if not isinstance(value, bool):
            raise ToytreeError(f"{key} must be a Boolean.")
    if delim is not None and (not isinstance(delim, str) or not delim):
        raise ToytreeError("delim must be a nonempty string.")
    if not isinstance(delim_join, str):
        raise ToytreeError("delim_join must be a string.")
    if delim is None and (delim_idxs is not None or delim_join != "_"):
        raise ToytreeError("delim_idxs and delim_join require delim.")
    resolved_imap = _resolve_tip_imap(tree, imap, allow_unmatched)

    norm_queries = _normalize_queries(queries)
    if norm_queries is None:
        nodes = list(tree[: tree.ntips] if tips_only else tree)
    else:
        nodes = tree.get_nodes(*norm_queries)
        if tips_only:
            nodes = [i for i in nodes if i.is_leaf()]

    idxs = _normalize_delim_idxs(delim_idxs)

    updates = {}
    for node in nodes:
        if node.name == "":
            continue
        new_name = node.name

        if delim is not None:
            parts = new_name.split(delim)
            if idxs is None:
                selected = parts
            else:
                selected = []
                for idx in idxs:
                    if (-len(parts)) <= idx < len(parts):
                        selected.append(parts[idx])
                    elif strict:
                        raise ToytreeError(
                            f"Delimiter index {idx} is missing for node "
                            f"{node.idx} ({node.name!r})."
                        )
            if selected:
                new_name = delim_join.join(selected)

        if fn is not None:
            new_name = fn(new_name)

        if new_name is not None:
            new_name = str(new_name)
            if new_name == "":
                if strict:
                    raise ToytreeError(
                        f"Empty replacement for node {node.idx}; "
                        "use set-data to clear names."
                    )
                continue
            if italic:
                has_italic = ("<i>" in new_name) and ("</i>" in new_name)
                if not has_italic:
                    new_name = f"<i>{new_name}</i>"
            if bold:
                has_bold = ("<b>" in new_name) and ("</b>" in new_name)
                if not has_bold:
                    new_name = f"<b>{new_name}</b>"
            updates[node.idx] = new_name

    selected_indices = {node.idx for node in nodes}
    for node, new_name in resolved_imap.items():
        if node.idx not in selected_indices:
            continue
        if new_name is None:
            continue
        new_name = str(new_name)
        if new_name == "":
            if strict:
                raise ToytreeError(
                    f"Empty replacement for node {node.idx}; "
                    "use set-data to clear names."
                )
            continue
        updates[node.idx] = new_name

    from toytree.data._src.metadata import validate_feature_values

    names = [updates.get(node.idx, node.name) for node in tree]
    validate_feature_values(names, tree.feature_metadata.get("name", {}))
    if require_unique and len(set(names[: tree.ntips])) != tree.ntips:
        raise ToytreeError("Resulting tip names are not unique.")
    result = tree if inplace else tree.copy()
    for idx, name in updates.items():
        result[idx].name = name
    return result
