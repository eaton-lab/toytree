"""Reproducible orchestration of independent fixed-model NNI searches."""

import time
import warnings

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import (
    _SequencePruning,
    _validate_tree_model,
)
from toytree.infer.src.search.sequence_search import (
    _validate_search_options,
    search_sequence_tree,
)
from toytree.mod._src.tree_move import _validate_move_tree
from toytree.rtree import random_topology
from toytree.utils import ToytreeError

__all__ = ["search_sequence_tree_multistart"]


def search_sequence_tree_multistart(
    trees,
    alignment,
    *,
    n_random=0,
    seed=None,
    model=None,
    rate_mixture=None,
    ambiguity="likelihood",
    max_rounds=10,
    max_evaluations=1000,
    max_length=10.0,
    max_iter=500,
    tol=1e-6,
    improvement_tol=1e-6,
    full=False,
    search_mode="standard",
):
    """Run independent NNI searches and return the best verified likelihood.

    Parameters
    ----------
    trees: ToyTree or iterable of ToyTree
        Supplied starts, in evaluation order. Empty is allowed if n_random > 0.
        Each must satisfy search_sequence_tree's binary topology, label, and
        length requirements. Malformed starts raise before any search runs.
        Duplicate topologies are retained: different lengths may affect a fit.
    alignment:
        Any alignment input accepted by search_sequence_tree. Prepare once and
        reuse its encoded observations for every start; input is unchanged.
    n_random: int
        Additional randomly labelled Yule topologies (default 0). They follow
        supplied starts and receive the alignment labels in sorted order,
        independently of alignment row order. All unrooted starting edges have
        length min(0.1, max_length / 2). They carry names, not supplied features.
    seed: int, Generator, SeedSequence, or None
        Random source for generated starts only. An integer reproduces their
        exact order and lengths. A supplied Generator is consumed normally.
        Duplicate random topologies are not removed or redrawn.
    model, rate_mixture, ambiguity:
        Fixed shared likelihood assumptions, identical across all starts.
    max_rounds, max_evaluations, max_length, max_iter, tol, improvement_tol:
        Controls passed to each independent search. Budgets are PER START.
        Increasing the number of starts increases the total allowed work.
    full: bool
        Return tree, best_start (zero-based), best_result, log_likelihood,
        starts (DataFrame), results (ordered tuple; None for failed initial
        fits), complete, and warnings. Otherwise return only the best tree.

    Notes
    -----
    A verified result stopped by a budget or numerical failure remains eligible
    to win. A failed initial fit has no result and cannot win. All failed initial
    fits raise. Scores are compared without rounding; exact ties retain the
    first start. complete requires every requested search to report completion;
    it does not imply a globally optimal topology. The starts table reports
    each endpoint's topology ID, likelihood gap to the best, stopping reason,
    warnings/errors, counts, and elapsed seconds. It does not report support:
    repeated endpoints measure search consistency, not statistical confidence.
    The existing single-start API and its defaults are unchanged.
    """
    if search_mode not in ("standard", "fast"):
        raise ToytreeError("search_mode must be 'standard' or 'fast'.")
    _validate_search_options(
        max_rounds,
        max_evaluations,
        max_length,
        max_iter,
        tol,
        improvement_tol,
        full,
    )
    if (
        isinstance(n_random, (bool, np.bool_))
        or not isinstance(n_random, (int, np.integer))
        or n_random < 0
    ):
        raise ToytreeError("n_random must be a nonnegative integer.")
    if isinstance(seed, (bool, np.bool_)) or not (
        seed is None
        or isinstance(
            seed, (int, np.integer, np.random.Generator, np.random.SeedSequence)
        )
    ):
        raise ToytreeError("seed must be an integer, Generator, SeedSequence, or None.")
    try:
        rng = np.random.default_rng(seed)
    except (ValueError, TypeError) as exc:
        raise ToytreeError("Invalid random seed.") from exc
    if isinstance(trees, ToyTree):
        starts = [trees]
    else:
        try:
            starts = list(trees)
        except TypeError as exc:
            raise ToytreeError("trees must be a ToyTree or iterable of trees.") from exc
    if not starts and not n_random:
        raise ToytreeError("Supply at least one tree or a positive n_random.")
    codes, labels = _alignment(alignment, "fractional", minimum=4)
    prepared = PreparedAlignment(codes, labels)
    supplied = len(starts)
    # Validate every supplied start before generating alternatives or fitting.
    for tree in starts:
        _validate_tree_model(tree, model)
        _validate_move_tree(tree)
        context = _SequencePruning(tree, prepared, model, ambiguity, rate_mixture)
        if (context.tip_observed == 0).any() or not (context.n_observed >= 2).any():
            raise ToytreeError(
                "Search requires observations at every tip and jointly observed sites."
            )
        groups, _ = edge_groups(tree, tree.get_tip_labels())
        if any(
            sum(tree[i].dist for i in indices) > max_length for _, indices in groups
        ):
            raise ToytreeError("Initial split sums exceed max_length.")
    for _ in range(n_random):
        tree = random_topology(
            len(labels), model="yule", names=sorted(labels), seed=rng
        ).unroot()
        for node in tree[:-1]:
            node._dist = min(0.1, max_length / 2)
        tree.treenode._dist = 0.0
        tree._update()
        # Also validate shared observation/model arguments in random-only runs.
        context = _SequencePruning(tree, prepared, model, ambiguity, rate_mixture)
        if (context.tip_observed == 0).any() or not (context.n_observed >= 2).any():
            raise ToytreeError(
                "Search requires observations at every tip and jointly observed sites."
            )
        starts.append(tree)
    del context
    results, rows = [], []
    options = dict(
        model=model,
        rate_mixture=rate_mixture,
        ambiguity=ambiguity,
        max_rounds=max_rounds,
        max_evaluations=max_evaluations,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        improvement_tol=improvement_tol,
        full=True,
        **({"search_mode": "fast"} if search_mode == "fast" else {}),
    )
    for index, tree in enumerate(starts):
        row = dict(
            start=index,
            source="supplied" if index < supplied else "random",
            initial_topology=tree.get_topology_id(),
            topology=None,
            log_likelihood=np.nan,
            stop_reason="initial_fit_failed",
            search_complete=False,
            proposals=0,
            accepted_moves=0,
            error="",
        )
        started = time.perf_counter()
        result = None
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                result = search_sequence_tree(tree, prepared, **options)
                row.update(
                    {
                        key: result[key]
                        for key in (
                            "log_likelihood",
                            "stop_reason",
                            "search_complete",
                            "proposals",
                            "accepted_moves",
                        )
                    }
                )
                row["topology"] = result["tree"].get_topology_id()
                row["error"] = "; ".join(result["errors"])
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                row["error"] = str(exc)
        row["seconds"] = time.perf_counter() - started
        row["warnings"] = tuple(dict.fromkeys(str(w.message) for w in caught))
        rows.append(row)
        results.append(result)
    available = [i for i, result in enumerate(results) if result is not None]
    if not available:
        detail = "; ".join(f"start {r['start']}: {r['error']}" for r in rows)
        raise ToytreeError("All initial sequence fits failed. " + detail)
    best_index = max(available, key=lambda i: results[i]["log_likelihood"])
    best = results[best_index]
    table = pd.DataFrame(rows).set_index("start")
    table["log_likelihood_gap"] = best["log_likelihood"] - table["log_likelihood"]
    complete = bool(table.search_complete.all())
    notes = [f"start {r['start']}: {note}" for r in rows for note in r["warnings"]]
    failures = sum(result is None for result in results)
    if failures:
        notes.append(
            f"{failures} start(s) failed before producing a verified fit; "
            "inspect starts.error."
        )
    if notes:
        reasons = table.loc[~table.search_complete, "stop_reason"].value_counts()
        detail = ", ".join(f"{reason}: {count}" for reason, count in reasons.items())
        summary = (
            f"Sequence multi-start search: {int(table.search_complete.sum())}/"
            f"{len(table)} starts completed. "
        )
        if detail:
            summary += f"Incomplete starts ({detail}). "
        if failures:
            summary += f"{failures} start(s) failed before a verified fit. "
        summary += "Warnings/errors are recorded in full=True starts and results."
        warnings.warn(summary, RuntimeWarning, stacklevel=2)
    if not full:
        return best["tree"]
    return dict(
        tree=best["tree"],
        best_start=best_index,
        best_result=best,
        log_likelihood=best["log_likelihood"],
        starts=table,
        results=tuple(results),
        complete=complete,
        warnings=notes,
    )
