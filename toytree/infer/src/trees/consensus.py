#!/usr/bin/env python

"""Consensus tree inference and feature mapping."""

from __future__ import annotations

import sys
from collections import defaultdict
from copy import deepcopy
from math import fsum
from typing import Iterable, Optional

import numpy as np

from toytree.core import Node, ToyTree

__all__ = [
    "consensus_tree",
    "consensus_features",
]


def _as_treelist(trees: Iterable[ToyTree]) -> list[ToyTree]:
    """Return trees as a concrete list."""
    if hasattr(trees, "treelist"):
        treelist = list(trees.treelist)
    else:
        treelist = list(trees)
    if not treelist:
        raise ValueError("at least one tree is required.")
    if any(not isinstance(i, ToyTree) for i in treelist):
        raise TypeError("all items in 'trees' must be ToyTree objects.")
    return treelist


def _validate_shared_tips(trees: list[ToyTree]) -> frozenset[str]:
    """Validate all trees share the same unique tip labels."""
    tips = None
    for idx, tree in enumerate(trees):
        if not isinstance(tree, ToyTree):
            raise TypeError("all inputs must be ToyTree objects.")
        labels = tree.get_tip_labels()
        if any(not isinstance(i, str) or not i.strip() for i in labels):
            raise ValueError("tip labels must be nonempty strings.")
        if len(set(labels)) != len(labels):
            raise ValueError(f"tip labels must be unique (tree index={idx}).")
        current = frozenset(labels)
        if tips is not None and current != tips:
            raise ValueError("all trees must contain the same set of tip labels.")
        tips = current
    return tips


def _validate_lengths(trees):
    """Reject invalid nonroot lengths; stored root stems are not sampled."""
    for tidx, tree in enumerate(trees):
        for node in tree[:-1]:
            if not np.isfinite(node.dist) or node.dist < 0:
                raise ValueError(
                    f"branch lengths must be finite and nonnegative "
                    f"(tree index={tidx}, node index={node.idx})."
                )


def _descendant_sets(tree):
    """Collect descendant labels in one postorder pass."""
    below = {}
    for node in tree:
        below[node] = (
            frozenset([node.name])
            if node.is_leaf()
            else frozenset().union(*(below[c] for c in node.children))
        )
    return below


def _split_nodes(tree, all_tips):
    """Group edges by split, including basal and serial unary duplicates."""
    groups = defaultdict(list)
    for node, clade in _descendant_sets(tree).items():
        if node.is_root() or clade == all_tips:
            continue
        groups[_canonical_split(clade, all_tips)].append(node)
    return dict(groups)


def _edge_value(nodes, feature):
    """Sum lengths, but do not silently combine incompatible metadata."""
    values = [_get_feature_value(n, feature) for n in nodes]
    values = [v for v in values if v is not None]
    if not values:
        return None
    if feature == "dist":
        try:
            value = fsum(values)
        except OverflowError as exc:
            raise ValueError("combined split length exceeds finite range.") from exc
        if not np.isfinite(value):
            raise ValueError("combined split length exceeds finite range.")
        return value
    if any(v != values[0] for v in values[1:]):
        raise ValueError(
            f"ambiguous {feature!r} values on edges representing one split; "
            "reconcile basal/unary metadata before mapping."
        )
    return values[0]


def _tip_contexts(tree, all_tips):
    """Incident tip partitions after suppressing degree-two vertices.

    This local attachment signature is independent of rooting and unary nodes.
    """
    below = _descendant_sets(tree)
    result = {}
    for tip in tree[: tree.ntips]:
        prev, cur = tip, tip.up
        while cur is not None:
            neighbors = list(cur.children) + ([cur.up] if cur.up else [])
            onward = [n for n in neighbors if n is not prev]
            if len(onward) != 1:
                break
            prev, cur = cur, onward[0]
        parts = []
        if cur is not None:
            for child in cur.children:
                part = below[child] - {tip.name}
                if part:
                    parts.append(part)
            if cur.up is not None:
                part = all_tips - below[cur] - {tip.name}
                if part:
                    parts.append(part)
        result[tip.name] = frozenset(parts)
    return result


def _canonical_split(clade: frozenset[str], all_tips: frozenset[str]) -> frozenset[str]:
    """Return canonical root-invariant representation of a split side."""
    if (not clade) or (clade == all_tips):
        return all_tips
    other = all_tips - clade
    if len(clade) < len(other):
        return clade
    if len(other) < len(clade):
        return other
    return clade if tuple(sorted(clade)) <= tuple(sorted(other)) else other


def _numeric_or_none(value) -> Optional[float]:
    """Return float(value) for finite numeric values else None."""
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_, str, complex, np.complexfloating)):
        return None
    if isinstance(value, (int, float, np.number)):
        try:
            value = float(value)
        except (OverflowError, ValueError):
            return None
        return value if np.isfinite(value) else None
    return None


def _normalize_features(features: Optional[list[str] | str]) -> list[str]:
    """Normalize feature argument to a list of feature names."""
    if features is None:
        return []
    if isinstance(features, str):
        features = [features]
    try:
        features = list(features)
    except TypeError as exc:
        raise TypeError("features must be a name or an iterable of names.") from exc
    if any(not isinstance(i, str) or not i.strip() for i in features):
        raise ValueError("feature names must be nonempty strings.")
    return features


SUMMARY_STATS = ("mean", "median", "std", "min", "max", "range", "count")


def _resolve_mapping_features(
    trees, features, edge_features, ultrametric=False, *, warn=True
):
    """Resolve ownership and validate numeric interpretation before mapping."""
    from toytree.data._src.metadata.ownership import validate_association
    from toytree.data._src.metadata.validation import validate_metadata

    nodes = list(dict.fromkeys(_normalize_features(features)))
    edges = list(dict.fromkeys(_normalize_features(edge_features)))
    if ultrametric and "height" not in nodes:
        nodes.append("height")
    for feature in dict.fromkeys(nodes + edges):
        sources = [t for t in trees if feature in t.features]
        if not sources:
            raise ValueError(f"requested feature not found in input trees: {feature!r}")
        owners = set()
        for source in sources:
            entry = validate_metadata(source.feature_metadata.get(feature, {}))
            if entry.get("type") in ("categorical", "probabilities"):
                raise ValueError(
                    f"cannot summarize {feature!r}: declared {entry['type']} "
                    "values are not numeric scalar measurements."
                )
            association = "edge" if feature in source.edge_features else "node"
            validate_association(feature, association)
            owners.add(association)
        if len(owners) != 1:
            raise ValueError(
                f"inconsistent association across sources for {feature!r}."
            )
        owner = owners.pop()
        if owner == "edge" and feature in nodes:
            if warn and feature in ("dist", "support"):
                print(
                    f"warning: {feature!r} was provided in features; "
                    "treating it as edge_features.",
                    file=sys.stderr,
                )
            nodes.remove(feature)
            if feature not in edges:
                edges.append(feature)
        elif owner == "node" and feature in edges:
            if feature != "height":
                raise ValueError(
                    f"requested edge feature {feature!r} has node association."
                )
            if warn:
                print(
                    "warning: 'height' was provided in edge_features; "
                    "treating it as features.",
                    file=sys.stderr,
                )
            edges.remove(feature)
            if feature not in nodes:
                nodes.append(feature)
    requested = set(nodes + edges)
    generated = {f"{f}_{stat}" for f in requested for stat in SUMMARY_STATS}
    if requested & generated:
        raise ValueError(
            "requested features conflict with generated summary names: "
            f"{sorted(requested & generated)}"
        )
    return nodes, edges


def _summary_metadata(tree, features, edge_features, sources=(), rooted=False):
    """Refresh output interpretation and ownership, retaining shared source notes.

    Summary names are reserved output slots and are replaced on repeated mapping.
    Source notes are nested so, for example, units are not attributed to counts.
    """
    from toytree.io.src.trees._values import pack

    tree._feature_metadata["support"] = {
        "association": "edge",
        "notes": {
            "statistic": "clade_frequency" if rooted else "split_frequency",
            "scale": "0-1",
        },
    }
    for feature in dict.fromkeys(list(features) + list(edge_features)):
        entries = [
            t.feature_metadata.get(feature, {}).get("notes", {})
            for t in sources
            if feature in t.features
        ]
        common = {}
        if entries:
            common = {
                k: deepcopy(v)
                for k, v in entries[0].items()
                if all(
                    k in entry and pack(entry[k]) == pack(v) for entry in entries[1:]
                )
            }
        for stat in SUMMARY_STATS:
            notes = {"source_feature": feature, "statistic": stat}
            if common:
                notes["source_notes"] = deepcopy(common)
            tree._feature_metadata[f"{feature}_{stat}"] = {
                "association": "edge" if feature in edge_features else "node",
                "notes": notes,
            }


def _get_feature_value(node: Node, feature: str) -> Optional[float]:
    """Return numeric feature from a node."""
    return _numeric_or_none(getattr(node, feature, None))


def _set_summary_attrs(node: Node, feature: str, values: list[float]) -> None:
    """Set summary attributes for one feature on one node."""
    arr = np.asarray(values, dtype=float)
    if arr.size == 0:
        for stat in ("mean", "median", "std", "min", "max", "range"):
            setattr(node, f"{feature}_{stat}", np.nan)
        setattr(node, f"{feature}_count", 0)
        return
    fmin = float(np.min(arr))
    fmax = float(np.max(arr))
    # Scaling avoids overflow in sums, squared deviations, and even medians.
    scale = float(np.max(np.abs(arr))) or 1.0
    scaled = arr / scale
    spread = fmax - fmin
    if not np.isfinite(spread):
        raise ValueError(f"summary range for {feature!r} exceeds finite range.")
    setattr(node, f"{feature}_mean", float(np.mean(scaled)) * scale)
    setattr(node, f"{feature}_median", float(np.median(scaled)) * scale)
    setattr(node, f"{feature}_std", float(np.std(scaled)) * scale)
    setattr(node, f"{feature}_min", fmin)
    setattr(node, f"{feature}_max", fmax)
    setattr(node, f"{feature}_range", spread)
    setattr(node, f"{feature}_count", int(arr.size))


def check_trees_set_for_ultrametric(trees: list[ToyTree]) -> None:
    """Raise if trees are not rooted+ultrametric."""
    _validate_lengths(trees)
    for tidx, tre in enumerate(trees):
        # Node heights require a rooted interpretation.
        if not tre.is_rooted():
            raise ValueError(
                "input trees are not rooted. Cannot use option ultrametric=True "
                f"(tree index={tidx})."
            )

        # In an ultrametric tree, all tip heights are ~0 in toytree's representation.
        tip_heights = np.fromiter(
            (node._height for node in tre[: tre.ntips]), dtype=float
        )
        if not np.allclose(tip_heights, 0.0, atol=1e-5):
            raise ValueError(
                "input trees are not ultrametric. Cannot use option ultrametric=True "
                f"(tree index={tidx})."
            )


def get_clade_frequencies(
    trees: Iterable[ToyTree],
) -> dict[frozenset[str], dict[str, object]]:
    """Return split frequencies and dist samples keyed by canonical clades."""
    # Validate input once and reuse normalized state in the full traversal.
    treelist = _as_treelist(trees)
    all_tips = _validate_shared_tips(treelist)
    ntrees = len(treelist)

    # Seed with the full clade so root-level metadata stays available.
    clades: dict[frozenset[str], dict[str, object]] = {
        all_tips: {"count": ntrees, "dist": []},
    }
    _validate_lengths(treelist)
    for tre in treelist:
        for key, nodes in _split_nodes(tre, all_tips).items():
            dist = _edge_value(nodes, "dist")
            data = clades.setdefault(key, {"count": 0, "dist": []})
            data["count"] += 1
            data["dist"].append(dist)

    # Deterministic ordering: frequency desc, clade-size desc, lexical key.
    ordered = sorted(
        clades,
        key=lambda c: (
            -int(clades[c]["count"]),
            -len(c),
            tuple(sorted(c)),
        ),
    )
    out = {clade: clades[clade] for clade in ordered}
    for clade, data in out.items():
        data["freq"] = int(data["count"]) / ntrees
    return out


def get_consensus_clades(
    clades: dict[frozenset[str], dict[str, object]],
    min_freq: float,
) -> dict[frozenset[str], dict[str, object]]:
    """Return non-conflicting clades above a frequency cutoff."""

    def _conflicts(a: frozenset[str], b: frozenset[str]) -> bool:
        if a.isdisjoint(b):
            return False
        if a.issubset(b):
            return False
        if a.issuperset(b):
            return False
        return True

    keep: dict[frozenset[str], dict[str, object]] = {}
    banned: set[frozenset[str]] = set()
    tol = 1e-12
    for clade, data in clades.items():
        if any(_conflicts(clade, bclade) for bclade in banned):
            continue
        freq = float(data["freq"])
        if freq < min_freq:
            continue
        conflicts = []
        for kclade in keep:
            if _conflicts(kclade, clade):
                conflicts.append(kclade)

        if not conflicts:
            keep[clade] = data
            continue

        # drop equal-frequency conflicting clades (collapse ambiguous split).
        if all(abs(freq - float(keep[c]["freq"])) <= tol for c in conflicts):
            banned.add(clade)
            for cclade in conflicts:
                keep.pop(cclade, None)
                banned.add(cclade)
    return keep


def build_consensus_tree(
    clades: dict[frozenset[str], dict[str, object]],
    sources=(),
) -> ToyTree:
    """Build consensus tree from a dict of compatible clades."""
    if not clades:
        raise ValueError("no clades available to build a consensus tree.")

    sclades = sorted(clades, key=len, reverse=True)
    root_clade = sclades.pop(0)
    root = Node()
    sets_to_nodes: dict[frozenset[str], Node] = {root_clade: root}

    for clade in sclades:
        name = str(*clade) if len(clade) == 1 else ""
        dist_values = [float(i) for i in clades[clade].get("dist", [])]
        node = Node(name=name, support=float(clades[clade]["freq"]), dist=0)
        _set_summary_attrs(node, "dist", dist_values)
        node._dist = node.dist_mean

        for eclade in sorted(sets_to_nodes, key=len):
            if clade.issubset(eclade):
                sets_to_nodes[eclade]._add_child(node)
                break
        sets_to_nodes[clade] = node

    tree = ToyTree(root)
    tree[-1].support = np.nan
    for nidx in range(tree.ntips):
        tree[nidx].support = np.nan

    _summary_metadata(tree, [], ["dist"], sources)
    return tree


def _map_features(tree, trees, features, edge_features, conditional, rooted):
    """Map one observation per matched source tree, without changing inputs."""
    treelist = _as_treelist(trees)
    all_tips = _validate_shared_tips([tree] + treelist)
    _validate_lengths([tree] + treelist)
    if rooted and not tree.is_rooted():
        raise ValueError("ultrametric=True requires a rooted target tree.")
    out = tree.copy() if rooted or tree.ntips < 3 else tree.unroot()
    feat_list = list(dict.fromkeys(_normalize_features(features)))
    edge_list = list(dict.fromkeys(_normalize_features(edge_features)))
    all_feats = list(dict.fromkeys(feat_list + edge_list))
    target_below = _descendant_sets(out)
    target_groups = _split_nodes(out, all_tips)
    contexts = _tip_contexts(out, all_tips) if conditional and not rooted else {}
    data = defaultdict(list)
    counts = defaultdict(int)
    for source in treelist:
        below = _descendant_sets(source)
        groups = _split_nodes(source, all_tips)
        # Rooted clades can also contain serial unary nodes. Count once per tree.
        clades = defaultdict(list)
        for n, clade in below.items():
            clades[clade].append(n)
        source_tips = {n.name: n for n in source[: source.ntips]}
        source_context = _tip_contexts(source, all_tips) if contexts else {}
        for node in out:
            clade = target_below[node]
            key = clade if rooted else _canonical_split(clade, all_tips)
            matches = clades.get(key, []) if rooted else groups.get(key, [])
            if matches:
                counts[node] += 1
            for feat in all_feats:
                if feat in edge_list:
                    if node.is_root() or (not rooted and clade == all_tips):
                        continue
                    if not rooted and node.is_leaf() and conditional:
                        if contexts[node.name] != source_context[node.name]:
                            continue
                    value = _edge_value([n for n in matches if not n.is_root()], feat)
                    # Two-tip drawings split their single edge at an arbitrary root.
                    if (
                        not rooted
                        and out.ntips == 2
                        and feat == "dist"
                        and value is not None
                    ):
                        total = _edge_value(target_groups.get(key, []), "dist")
                        fraction = node.dist / total if total else 0.5
                        value *= fraction
                else:
                    if node.is_leaf():
                        candidates = [source_tips[node.name]]
                    elif rooted:
                        candidates = matches
                    elif clade == all_tips:
                        continue  # no root-invariant internal node at an arbitrary root
                    else:
                        candidates = [n for n in matches if not n.is_leaf()]
                    # Non-additive node metadata must be unambiguous too.
                    value = _edge_value(candidates, feat)
                if value is not None:
                    data[node, feat].append(value)
    for node in out:
        node.support = (
            counts[node] / len(treelist)
            if not node.is_leaf() and not node.is_root()
            else np.nan
        )
        for feat in all_feats:
            _set_summary_attrs(node, feat, data[node, feat])
    # Unrooting can remove the sole stored occurrence of a root-only feature.
    # Keep surviving annotations without inventing null values on other nodes.
    stored = set(out.features)
    out._feature_metadata = {
        k: v for k, v in out._feature_metadata.items() if k in stored
    }
    _summary_metadata(out, feat_list, edge_list, treelist, rooted=rooted)
    return out


def map_features_from_unrooted_trees_to_unrooted_tree(
    tree: ToyTree,
    trees: Iterable[ToyTree],
    features: Optional[list[str] | str] = None,
    edge_features: Optional[list[str] | str] = None,
    conditional: bool = False,
) -> ToyTree:
    """Map numeric summaries by unrooted split; terminal context is optional."""
    return _map_features(tree, trees, features, edge_features, conditional, False)


def map_features_from_rooted_trees_to_rooted_tree(
    tree: ToyTree,
    trees: Iterable[ToyTree],
    features: Optional[list[str] | str] = None,
    edge_features: Optional[list[str] | str] = None,
    conditional: bool = False,
) -> ToyTree:
    """Map numeric summaries by rooted clade; conditional has no extra effect."""
    treelist = _as_treelist(trees)
    check_trees_set_for_ultrametric(treelist)
    return _map_features(tree, treelist, features, edge_features, conditional, True)


def consensus_features(
    tree: ToyTree,
    trees: Iterable[ToyTree],
    features: Optional[list[str] | str] = None,
    edge_features: Optional[list[str] | str] = None,
    ultrametric: bool = False,
    conditional: bool = False,
) -> ToyTree:
    """Map consensus support and feature summaries onto a target tree.

    This function summarizes feature values across a set of source trees and
    maps the resulting statistics onto matching clades of a target tree.
    With no requested features, map support alone. Only features entered in
    ``features`` and/or ``edge_features`` are
    summarized, with height added automatically for ultrametric=True.
    Internal support is refreshed from source frequencies. Requested summaries
    with no observations are NaN with count zero; unrelated annotations remain.
    Mapping adds annotations; it does not replace branch lengths or node heights.
    Standard deviations use the population convention (ddof=0). Nonfinite and
    nonnumeric feature values are omitted. Conflicting finite metadata on basal
    or unary edges representing the same split raises ValueError instead of
    selecting an arbitrary value. Only dist is additive. Declared categorical
    and probability features cannot be averaged. Ownership must agree across
    sources; edge-owned features entered in ``features`` are routed automatically.
    Generated summary names are reserved: existing values and metadata in these
    slots are replaced, but requesting one as another input feature is an error.
    Compatible source notes are retained under ``notes.source_notes``. Root stems
    are not sampled. Unrooted mapping removes a bifurcating target root when
    possible, discarding annotations belonging only to that removed root; use
    ultrametric=True to retain a rooted target.

    Parameters
    ----------
    tree: ToyTree
        Target tree onto which summaries are mapped. It must share the same
        tip set as the source trees.
    trees: Iterable[ToyTree]
        A list-like collection of source ``ToyTree`` objects with identical
        tip sets.
    features: list[str] | str | None
        Optional node-feature name(s) to summarize. Declared edge-owned
        features are routed to edge mapping. Non-numeric samples are ignored;
        categorical/probability declarations are rejected.
    edge_features: list[str] | str | None
        Optional edge-feature name(s) to summarize.
        Summary outputs for these are registered as edge features.
    ultrametric: bool
        If ``True``, requires rooted ultrametric source trees and includes
        height summaries (``height_*``) as node-feature outputs.
    conditional: bool
        In unrooted mapping, restrict terminal edge-feature samples to source
        trees with the same local attachment (the same incident tip partitions)
        as the target. Samples use the terminal edge's own value. Internal
        edges always require a matching split. Has no additional effect in
        rooted mapping. Defaults to False in both API entrypoints.

    Returns
    -------
    ToyTree
        A new tree with mapped support and summary fields. For each mapped
        feature, the following fields are created:
        ``*_mean``, ``*_median``, ``*_std``, ``*_min``, ``*_max``,
        ``*_range``, and ``*_count``.

    Raises
    ------
    ValueError
        If requested features are not found or have incompatible metadata in
        source trees, if tip sets do not match, or when ``ultrametric=True``
        is requested with non-rooted/non-ultrametric source trees.
    TypeError
        If any item in ``trees`` is not a ``ToyTree``.

    Examples
    --------
    >>> import toytree
    >>> trees = toytree.mtree([
    ...     "((a:1,b:1):3,(c:3,(d:2,e:2):1):1);",
    ...     "((a:1,b:1):3,(c:3,(d:2,e:2):1):1);",
    ...     "((a:1,b:1):3,(e:2,(c:3,d:2):1):1);",
    ... ])
    >>> ctree = toytree.infer.consensus_tree(trees, min_freq=0.5)
    >>> ftree = toytree.infer.consensus_features(
    ...     ctree, trees, edge_features=["dist"], conditional=False
    ... )
    >>> ftree.get_node_data(["dist_mean", "dist_std"]).head()
    """
    for name, value in (("ultrametric", ultrametric), ("conditional", conditional)):
        if not isinstance(value, (bool, np.bool_)):
            raise TypeError(f"{name} must be a Boolean.")
    treelist = _as_treelist(trees)
    feat_list, edge_feat_list = _resolve_mapping_features(
        treelist,
        features,
        edge_features,
        ultrametric,
    )

    if ultrametric:
        check_trees_set_for_ultrametric(treelist)
        return map_features_from_rooted_trees_to_rooted_tree(
            tree=tree,
            trees=treelist,
            features=feat_list,
            edge_features=edge_feat_list,
            conditional=conditional,
        )
    return map_features_from_unrooted_trees_to_unrooted_tree(
        tree=tree,
        trees=treelist,
        features=feat_list,
        edge_features=edge_feat_list,
        conditional=conditional,
    )


def consensus_tree(trees: Iterable[ToyTree], min_freq: float = 0.0) -> ToyTree:
    """Infer a frequency-filtered compatible consensus of unrooted splits.

    The input trees must all contain the same set of unique tip labels.
    Splits are collected across trees, filtered to non-conflicting clades,
    and retained if their observed frequency is >= ``min_freq``.

    Parameters
    ----------
    trees: Iterable[ToyTree]
        A list-like collection of ``ToyTree`` objects with identical tip
        sets.
    min_freq: float
        Minimum clade frequency required for inclusion in the consensus.
        Must be finite and in [0, 1]. The cutoff is inclusive: 0.5 admits
        splits occurring exactly half the time, unless tied conflicts remove
        them. 1.0 gives strict consensus. The default 0.0 also considers
        compatible minority splits in descending frequency order, collapsing
        equal-frequency conflicts rather than breaking ties arbitrarily.

    Returns
    -------
    ToyTree
        An unrooted consensus tree with split support stored on internal
        nodes and distance summary features on edges, including:
        ``dist_mean``, ``dist_median``, ``dist_std``, ``dist_min``,
        ``dist_max``, ``dist_range``, and ``dist_count``. Lengths are means
        across trees containing the split. Basal and serial unary lengths
        are combined; root stems are excluded. A two-tip result represents
        its single edge as two equal halves; a one-tip result retains its name.

    Raises
    ------
    ValueError
        If ``min_freq`` is outside [0, 1], if the tree set is empty, or if
        trees do not share the same tip set.
    TypeError
        If any item in ``trees`` is not a ``ToyTree``.

    See Also
    --------
    consensus_features
        Map summary statistics for selected node and edge features from a
        set of trees onto a target tree (including a consensus tree).

    Examples
    --------
    >>> import toytree
    >>> trees = toytree.mtree([
    ...     "((a:1,b:1):3,(c:3,(d:2,e:2):1):1);",
    ...     "((a:1,b:1):3,(c:3,(d:2,e:2):1):1);",
    ...     "((a:1,b:1):3,(e:2,(c:3,d:2):1):1);",
    ... ])
    >>> ctree = toytree.infer.consensus_tree(trees, min_freq=0.5)
    >>> ctree.get_node_data(["support", "dist_mean"]).head()
    """
    if (
        isinstance(min_freq, (bool, np.bool_))
        or not isinstance(min_freq, (int, float, np.integer, np.floating))
        or not np.isfinite(min_freq)
        or not 0 <= min_freq <= 1
    ):
        raise ValueError("min_freq must be a finite number in [0, 1].")
    treelist = _as_treelist(trees)
    tips = _validate_shared_tips(treelist)
    _validate_lengths(treelist)
    if len(tips) == 1:
        return ToyTree(Node(name=next(iter(tips)), dist=0))
    clade_freqs = get_clade_frequencies(treelist)
    if len(tips) == 2:
        # No identifiable unrooted root position: bisect the one mean edge.
        key = _canonical_split(frozenset([min(tips)]), tips)
        samples = [v / 2 for v in clade_freqs[key]["dist"]]
        clade_freqs = {tips: {"freq": 1.0, "dist": []}}
        for tip in sorted(tips):
            clade_freqs[frozenset([tip])] = {"freq": 1.0, "dist": samples}
    fclade_freqs = get_consensus_clades(clade_freqs, min_freq=min_freq)
    return build_consensus_tree(fclade_freqs, sources=treelist)
