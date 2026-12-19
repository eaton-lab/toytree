"""Unrooted matrix-representation parsimony (MRP) supertrees.

Source splits are equally weighted binary characters; unsampled taxa are
unknown states. Branch lengths, input roots, and supports are not evidence.
"""

import warnings
from collections.abc import Iterable
from numbers import Integral

import numpy as np
import pandas as pd

from toytree.core import Node, ToyTree
from toytree.core.multitree import MultiTree
from toytree.pcm.src.parsimony.parsimony import _SankoffScorer
from toytree.utils import ToytreeError

__all__ = ["get_mrp_matrix", "mrp_supertree"]


def get_mrp_matrix(trees: MultiTree | Iterable[ToyTree]) -> pd.DataFrame:
    """Encode informative unrooted splits over the union of source taxa.

    Parameters
    ----------
    trees : MultiTree or iterable of ToyTree
        Nonempty collection. Tip names must be unique, nonempty strings
        within each tree. The same name across trees denotes the same taxon.

    Returns
    -------
    pandas.DataFrame
        Nullable Int8 characters indexed by sorted taxon names. MultiIndex
        columns (source, split) identify zero-based source and split indices.
        The lexically first split side is 0, the other is 1, and absent taxa
        are pd.NA. A source contributes each informative split once, including
        across a binary root or unary chain. Repeated source trees retain
        their multiplicity. Empty character sets yield a zero-column frame.

    Notes
    -----
    Only splits with at least two tips on each side are informative here.
    Roots, branch lengths (including zero edges), and support are ignored.
    No source topology, labels, or node features are modified.
    """
    if isinstance(trees, MultiTree):
        trees = trees.treelist
    try:
        sources = list(trees)
    except TypeError as exc:
        raise ToytreeError("trees must be an iterable of ToyTree objects.") from exc
    if not sources:
        raise ToytreeError("at least one source tree is required.")
    labels = set()
    for tree in sources:
        if not isinstance(tree, ToyTree):
            raise ToytreeError("all sources must be ToyTree objects.")
        names = tree.get_tip_labels()
        if any(not isinstance(x, str) or not x.strip() for x in names):
            raise ToytreeError("tip names must be nonempty strings.")
        if len(set(names)) != len(names):
            raise ToytreeError("tip names must be unique within each source tree.")
        labels.update(names)
    labels = sorted(labels)
    columns, keys = [], []
    for source, tree in enumerate(sources):
        taxa = frozenset(tree.get_tip_labels())
        below, splits = {}, set()
        for node in tree:
            clade = (
                frozenset([node.name])
                if node.is_leaf()
                else frozenset().union(*(below[c] for c in node.children))
            )
            below[node] = clade
            other = taxa - clade
            if min(len(clade), len(other)) >= 2:
                splits.add(tuple(sorted((tuple(sorted(clade)), tuple(sorted(other))))))
        for split, (left, right) in enumerate(sorted(splits)):
            states = {**dict.fromkeys(left, 0), **dict.fromkeys(right, 1)}
            columns.append(
                pd.array([states.get(name, pd.NA) for name in labels], dtype="Int8")
            )
            keys.append((source, split))
    result = pd.DataFrame({i: col for i, col in enumerate(columns)}, index=labels)
    result.columns = pd.MultiIndex.from_tuples(keys, names=["source", "split"])
    result.index.name = "taxon"
    return result


class _MRPScorer:
    """Align and compress binary characters, preserving multiplicity."""

    def __init__(self, matrix):
        self.labels = list(matrix.index)
        values = matrix.to_numpy(dtype=np.int8, na_value=-1).T
        patterns = {}
        for row in values:
            row = row.copy()
            known = row != -1
            if known.any() and row[np.flatnonzero(known)[0]] == 1:
                row[known] = 1 - row[known]
            key = tuple(row)
            patterns[key] = patterns.get(key, 0) + 1
        self.patterns = np.array(list(patterns), dtype=np.int8).reshape(
            -1, len(self.labels)
        )
        self.weights = np.array(list(patterns.values()), dtype=np.int64)
        self.positions = {name: i for i, name in enumerate(self.labels)}

    def score(self, tree):
        """Return the exact equal-cost score on a fixed topology."""
        names = tree.get_tip_labels()
        if len(names) != len(self.labels) or set(names) != set(self.labels):
            raise ToytreeError("candidate tips must uniquely match matrix taxa.")
        if not len(self.weights):
            return 0
        order = [self.positions[name] for name in names]
        kernel = _SankoffScorer(tree, 2, min(64, len(self.weights)))
        total = 0
        for first in range(0, len(self.weights), 64):
            chunk = self.patterns[first : first + 64, :][:, order]
            scores = kernel.score(chunk)
            total += int(scores.astype(np.int64) @ self.weights[first : first + 64])
        return total


def _unit_tree(tree):
    """Use unit placeholders, root stem zero, and unknown support."""
    for node in tree:
        node._dist = 0.0 if node.is_root() else 1.0
        node._support = np.nan
    tree._update()
    return tree


def _star(labels):
    """Create the unresolved tree on all labels."""
    if len(labels) == 1:
        return ToyTree(Node(name=labels[0], dist=0))
    root = Node(dist=0)
    for label in labels:
        root._add_child(Node(name=label, dist=1))
    return ToyTree(root)


def _insert_tip(tree, edge, name):
    """Subdivide an existing edge to add one tip without biological lengths."""
    result = tree.copy()
    child = result[edge]
    parent = child.up
    junction = Node(dist=1)
    position = parent._children.index(child)
    parent._children = (
        parent._children[:position] + (junction,) + parent._children[position + 1 :]
    )
    junction._up = parent
    junction._add_child(child)
    junction._add_child(Node(name=name, dist=1))
    result._update()
    return result


def _random_addition(labels, rng):
    """Add shuffled taxa to uniformly sampled current edges."""
    order = list(rng.permutation(labels))
    tree = _star(order[:3])
    for name in order[3:]:
        tree = _insert_tip(tree, int(rng.integers(tree.nnodes - 1)), name)
    return tree


def _validate_coverage(matrix):
    """Reject taxa and components not joined by informative source coverage."""
    covered, components = set(), []
    for column in matrix:
        known = set(matrix.index[matrix[column].notna()])
        covered.update(known)
        merged = known.copy()
        remaining = []
        for component in components:
            if component & known:
                merged.update(component)
            else:
                remaining.append(component)
        components = remaining + [merged]
    missing = set(matrix.index) - covered
    if missing:
        raise ToytreeError(
            f"taxa absent from all informative characters: {sorted(missing)}"
        )
    if len(components) > 1:
        raise ToytreeError(
            "informative taxon coverage is disconnected; "
            "connecting relationships are unidentified."
        )


def mrp_supertree(
    trees: MultiTree | Iterable[ToyTree],
    *,
    nstarts: int = 10,
    seed: int | np.random.Generator | None = None,
    max_evaluations: int = 50000,
    start_method: str = "stepwise",
    ratchet_iterations: int = 2,
    spr_candidates: int = 32,
    max_time: float | None = None,
    max_trees: int = 100,
    full: bool = False,
) -> ToyTree | dict:
    """Infer an unrooted MRP supertree with bounded heuristic search.

    Source splits have equal weight; absent taxa are unknown. Source roots,
    lengths and supports are ignored. The taxon union defines the output.

    Parameters
    ----------
    nstarts : int, default=10
        Independent randomized starts. Remaining score evaluations are divided
        among remaining starts; unused allocations carry forward.
    seed : int, numpy.random.Generator, or None
        Random state for starts, ratchet weights, and sampled SPR proposals.
    max_evaluations : int, default=50000
        Global score-computation budget, including partial stepwise trees.
        Cached pattern scores are free; evicted scores count when recomputed.
    start_method : str, default="stepwise"
        Greedy parsimony addition in random taxon order, with random ties.
        "random" inserts each taxon on a random edge. If its allocation runs
        low, stepwise addition finishes by random insertion.
    ratchet_iterations : int, default=2
        After initial NNI descent, temporarily double independently sampled
        characters (probability 0.25), descend, restore weights and descend.
        Multiplicities of compressed patterns are respected. Zero disables.
    spr_candidates : int, default=32
        Number of sampled subtree-prune/regraft proposals after each restored
        NNI descent. Polish an improving proposal with NNI. Zero disables.
        This does not search the complete SPR neighborhood.
    max_time : float or None
        Optional seconds for search, excluding encoding and final output
        construction. Checked between candidates; one complete initial tree
        is always scored, so this is a soft limit, not a hard deadline.
    max_trees : int, default=100
        Maximum tied best trees retained, chosen by sorted split-bitset keys.
    full : bool, default=False
        Return tree, score, best_trees, evaluations, completed_starts,
        start_results, stopping_reason, elapsed_seconds, cache_hits,
        improvements, best_trees_encountered and best_trees_truncated.
        Improvements record the original objective, evaluation count, phase
        and elapsed seconds. A completed start finishes every requested phase.
        Per-start moves count completed descents; interrupted descents may
        have additional moves. final_score scores the last accepted topology.

    Notes
    -----
    NNI uses exact directional binary Sankoff messages and accepts strict
    improvements. The ratchet may traverse worse original scores, but every
    reported winner is scored with original weights. Local optima and sampled
    SPR checks do not certify global optimality. Tied winners are encountered
    candidates, not all optimal trees or a confidence distribution. Budget
    exhaustion warns and returns the best complete candidate encountered.

    Nonroot edges have placeholder length one, support NaN, and root stem
    zero; draw with use_edge_lengths=False. No informative characters returns
    a star with score zero. Disconnected informative coverage or taxa absent
    from every informative character raise ToytreeError. Connected coverage
    alone does not guarantee identifiable relationships.
    """
    from time import perf_counter

    from toytree.infer.src.trees._mrp_search import (
        BudgetStop,
        Search,
        pattern_scores,
        spr_proposals,
        to_tree,
        topology_key,
    )

    for name, value, minimum in (
        ("nstarts", nstarts, 1),
        ("max_evaluations", max_evaluations, 1),
        ("ratchet_iterations", ratchet_iterations, 0),
        ("spr_candidates", spr_candidates, 0),
        ("max_trees", max_trees, 1),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
            or value < minimum
        ):
            raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    if start_method not in ("random", "stepwise"):
        raise ToytreeError("start_method must be 'random' or 'stepwise'.")
    if max_time is not None:
        if (
            isinstance(max_time, (bool, np.bool_))
            or not isinstance(max_time, (int, float))
            or not np.isfinite(max_time)
            or max_time <= 0
        ):
            raise ToytreeError("max_time must be a positive finite number of seconds.")
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    rng = np.random.default_rng(seed)
    matrix = get_mrp_matrix(trees)
    labels = list(matrix.index)
    if matrix.shape[1] == 0:
        tree = _unit_tree(_star(labels))
        result = dict(
            tree=tree,
            score=0,
            best_trees=MultiTree([tree.copy()]),
            completed_starts=0,
            evaluations=0,
            stopping_reason="no_informative_characters",
            start_results=[],
            elapsed_seconds=0.0,
            cache_hits=0,
            improvements=[],
            best_trees_encountered=1,
            best_trees_truncated=False,
        )
        return result if full else tree
    _validate_coverage(matrix)
    scorer = _MRPScorer(matrix)
    search = Search(scorer, rng, max_evaluations, max_time, max_trees)
    records = []
    start_seeds = rng.integers(0, 2**63 - 1, size=nstarts)
    for idx in range(nstarts):
        if search.count >= max_evaluations or (search.timed_out() and search.winners):
            break
        search.bound = search.count + max(
            1, (max_evaluations - search.count) // (nstarts - idx)
        )
        rng = search.rng = np.random.default_rng(start_seeds[idx])
        search.phase = "start"
        graph = search.start(start_method)
        # Always score one complete candidate, even if initialization exceeds time.
        saved_time = search.max_time
        if not search.winners:
            search.max_time = None
        try:
            initial = search.evaluate(
                topology_key(graph, len(labels)),
                lambda: pattern_scores(graph, search.tips),
                graph,
                scorer.weights,
            )
        except BudgetStop:
            break
        finally:
            search.max_time = saved_time
        record = dict(
            initial_score=initial,
            final_score=initial,
            moves=0,
            completed=False,
            evaluations_before=search.count,
            allocation=search.bound,
            phase="nni",
        )
        try:
            for iteration in range(ratchet_iterations + 1):
                if iteration:
                    search.phase = "ratchet"
                    weights = scorer.weights + rng.binomial(scorer.weights, 0.25)
                    graph, _, moves = search.descend(graph, weights)
                    record["moves"] += moves
                search.phase = "nni"
                graph, score, moves = search.descend(graph, scorer.weights)
                record["moves"] += moves
                record["final_score"] = score
                search.phase = "spr"
                candidate, best = graph, score
                for trial in spr_proposals(graph, rng, spr_candidates):
                    value = search.evaluate(
                        topology_key(trial, len(labels)),
                        lambda: pattern_scores(trial, search.tips),
                        trial,
                        scorer.weights,
                    )
                    if value < best:
                        candidate, best = trial, value
                if best < score:
                    search.phase = "nni"
                    graph, score, moves = search.descend(candidate, scorer.weights)
                    record["moves"] += moves
                    record["final_score"] = score
            record["completed"] = True
        except BudgetStop:
            accepted = getattr(search, "current", graph)
            record["final_score"] = int(
                pattern_scores(accepted, search.tips).astype(np.int64) @ scorer.weights
            )
        record["phase"] = search.phase
        record["evaluations_after"] = search.count
        records.append(record)
    winners = [
        to_tree(search.winners[k], labels)
        for k in sorted(search.winners, key=lambda k: tuple(sorted(k[1])))
    ]
    completed = sum(r["completed"] for r in records)
    exhausted = completed != nstarts
    reason = "time_budget" if search.timed_out() else "evaluation_budget"
    result = dict(
        tree=winners[0].copy(),
        score=int(search.best),
        best_trees=MultiTree(winners),
        completed_starts=completed,
        evaluations=search.count,
        stopping_reason=reason if exhausted else "nni_local_optima",
        start_results=records,
        elapsed_seconds=perf_counter() - search.begin,
        cache_hits=search.hits,
        improvements=search.history,
        best_trees_encountered=len(search.best_keys),
        best_trees_truncated=len(search.best_keys) > len(winners),
    )
    if exhausted:
        warnings.warn(
            "MRP search budget exhausted before all requested starts completed; "
            "returning the best encountered tree.",
            UserWarning,
            stacklevel=2,
        )
    return result if full else result["tree"]
