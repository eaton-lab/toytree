"""Bounded perturb-and-refine searches with a fixed likelihood model."""

import warnings

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import _validate_tree_model
from toytree.infer.src.search._sequence_adaptive import _adaptive_search
from toytree.infer.src.search._sequence_perturbation import _sample_nni_neighbor
from toytree.infer.src.search.sequence_search import (
    _validate_search_options,
    search_sequence_tree,
)
from toytree.utils import ToytreeError

__all__ = ["search_sequence_tree_perturb"]


def search_sequence_tree_perturb(
    tree,
    alignment,
    *,
    n_perturbations=5,
    perturbation_steps=3,
    seed=None,
    model=None,
    rate_mixture=None,
    ambiguity="likelihood",
    verify_neighbors=True,
    max_rounds=20,
    max_evaluations=1000,
    max_refits=200,
    max_evaluations_per_attempt=None,
    max_refits_per_attempt=None,
    allocation="fixed",
    max_length=10.0,
    max_iter=500,
    tol=1e-6,
    improvement_tol=1e-6,
    full=False,
    search_mode="standard",
):
    """Refine a tree, then refine seeded NNI walks from the best verified tree.

    Substitution parameters and the rate mixture remain fixed. Each perturbation
    starts from the current best tree and makes ``perturbation_steps`` uniformly
    selected moves from sorted unique one-NNI neighborhoods, retaining lengths.
    Moves can undo one another; walk length is not topology distance. Repeated
    starts are recorded and retained. A worse challenger can undergo refinement,
    but replaces the best only with a verified gain greater than improvement_tol.

    ``max_evaluations`` and ``max_refits`` are TOTAL budgets across the initial
    search and every perturbation, unlike the per-start multi-start API. They
    count local proposals and full fits respectively (including initial/failed
    fits); they do not count optimizer evaluations. ``max_rounds`` is per run;
    ``max_iter`` bounds each fit. Random moves have their own finite bound of
    n_perturbations * perturbation_steps. At least one full fit is required.
    verify_neighbors enables full-neighbor checking when a local search stalls.

    Optional positive ``max_evaluations_per_attempt`` and
    ``max_refits_per_attempt`` cap each run, including attempt zero, at the
    smaller of this cap and the remaining total. None preserves the previous
    behavior. Unused work stays available to later runs; there is no automatic
    redistribution after all requested attempts. To reserve enough work for
    every run, supply total budgets at least (n_perturbations + 1) times each
    per-attempt cap. Caps bound work, not elapsed time or optimizer evaluations.
    A run stopped by a cap remains incomplete even if every run was attempted.
    The attempts table records proposal_limit, refit_limit, and budget_scope
    (attempt or total for a budget stop; None otherwise). A tied cap and total
    limit is reported as total.

    ``allocation="adaptive"`` instead gives each new start an initial share
    of 1 / (n_perturbations + 1) of each total budget, rounded down with a
    minimum of one. An unfinished scan or audit retains its cache, candidate
    order, fitted candidates, and pending decision. Its next allowance doubles
    so it can finish that decision even without an accepted move. At a round
    boundary, continuation instead requires accepted topology moves AND a new
    global best score. Otherwise the next perturbation receives the initial
    shares. Actual allowances never exceed remaining totals. Omit fixed
    per-attempt caps with this option; default "fixed" behavior is unchanged.

    Adaptive continuations do not repeat initial fitting or completed proposals
    and refits. max_rounds bounds newly started rounds per chunk; finishing a
    pending round is not another round. No random draws occur on continuation.
    At the global proposal limit, a partial scan can use remaining full fits
    to verify already evaluated improving candidates in local-score order.
    No new proposals are added and the partial neighborhood remains incomplete.
    Unverified candidates are discarded when the available fits run out.
    This can spend the budget before every requested perturbation starts.

    The attempts table has one row per chunk, adding start (zero-based restart
    ID), kind (initial/continuation/perturbation), pending_work, and
    continue_eligible. Eligibility does not guarantee remaining allowance.
    Work counts in results are per chunk; history is cumulative within a start.
    Snapshots own their data and do not change when the search resumes.
    complete requires every requested start's final chunk to complete.
    best_attempt indexes chunks; a completed continuation of the same best fit
    updates its completion flags without claiming another score improvement.
    Adaptive allocation is a heuristic and can be worse than fixed allocation
    or a longer single run. Retained state is private, in-memory, and tied to
    the fixed inputs/model; there is no public checkpoint or serialization API.

    A failed initial search raises. A failed perturbed initial fit is recorded
    and consumes one full fit; subsequent attempts may proceed. Budget-limited
    verified results remain eligible. No global optimum or support is inferred.
    Seed accepts an integer, Generator, SeedSequence, or None.

    By default return an independent ToyTree. full=True returns tree,
    log_likelihood, best_result, best_attempt, attempts (DataFrame), results
    (ordered tuple), proposals, full_refits, perturbation_moves, stop_reason,
    complete, and warnings. Attempt zero is the initial search. complete means
    all requested attempts completed their local checks, not global optimality.
    The attempts table records duplicates, scores, acceptance, failures, and
    best score after each attempt. Full reports retain all per-run fit reports.
    """
    if search_mode not in ("standard", "fast"):
        raise ToytreeError("search_mode must be 'standard' or 'fast'.")
    _validate_search_options(
        max_rounds, max_evaluations, max_length, max_iter, tol, improvement_tol, full
    )
    for name, value, minimum in (
        ("n_perturbations", n_perturbations, 0),
        ("perturbation_steps", perturbation_steps, 1),
        ("max_refits", max_refits, 1),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer))
            or value < minimum
        ):
            raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    for name, value in (
        ("max_evaluations_per_attempt", max_evaluations_per_attempt),
        ("max_refits_per_attempt", max_refits_per_attempt),
    ):
        if value is not None and (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer))
            or value < 1
        ):
            raise ToytreeError(f"{name} must be a positive integer or None.")
    if not isinstance(allocation, str) or allocation not in ("fixed", "adaptive"):
        raise ToytreeError("allocation must be 'fixed' or 'adaptive'.")
    if allocation == "adaptive" and (
        max_evaluations_per_attempt is not None or max_refits_per_attempt is not None
    ):
        raise ToytreeError("Omit per-attempt caps with adaptive allocation.")
    if not isinstance(verify_neighbors, bool):
        raise ToytreeError("verify_neighbors must be Boolean.")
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
    _validate_tree_model(tree, model)
    codes, labels = _alignment(alignment, "fractional", minimum=4)
    prepared = PreparedAlignment(codes, labels)
    options = dict(
        model=model,
        rate_mixture=rate_mixture,
        ambiguity=ambiguity,
        verify_neighbors=verify_neighbors,
        max_rounds=max_rounds,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        improvement_tol=improvement_tol,
        full=True,
        **({"search_mode": "fast"} if search_mode == "fast" else {}),
    )
    if allocation == "adaptive":
        adaptive_options = {
            key: value
            for key, value in options.items()
            if key not in {"full", "search_mode"}
        }
        report = _adaptive_search(
            tree,
            prepared,
            max_evaluations=max_evaluations,
            max_refits=max_refits,
            n_perturbations=n_perturbations,
            perturbation_steps=perturbation_steps,
            seed=rng,
            **adaptive_options,
        )
        if search_mode == "fast":
            reason = "Adaptive allocation currently uses the standard resumable search."
            report["search_configuration"] = dict(
                requested_mode="fast",
                effective_mode="standard",
                fallback_reason=reason,
            )
            report["warnings"].append(reason)
            warnings.warn(reason, RuntimeWarning, stacklevel=2)
        if not report["complete"]:
            report["warnings"].append(
                f"Adaptive perturbation search stopped: {report['stop_reason']}; "
                "some requested checks are incomplete."
            )
        if report["warnings"]:
            warnings.warn(
                "Sequence perturbation search has warnings or incomplete attempts; "
                "returning the best verified tree. Inspect full=True reports.",
                RuntimeWarning,
                stacklevel=2,
            )
        return report if full else report["tree"]
    rows, results, notes, seen = [], [], [], set()
    proposals = refits = moves = 0
    best = None
    best_attempt = 0
    stop = "attempts_finished"
    for attempt in range(n_perturbations + 1):
        if attempt and (proposals >= max_evaluations or refits >= max_refits):
            stop = "max_evaluations" if proposals >= max_evaluations else "max_refits"
            break
        remaining_proposals = max_evaluations - proposals
        remaining_refits = max_refits - refits
        proposal_limit = min(
            remaining_proposals,
            remaining_proposals
            if max_evaluations_per_attempt is None
            else max_evaluations_per_attempt,
        )
        refit_limit = min(
            remaining_refits,
            remaining_refits
            if max_refits_per_attempt is None
            else max_refits_per_attempt,
        )
        candidate = tree
        walk = []
        if attempt:
            candidate = best["tree"].copy()
            for _ in range(perturbation_steps):
                candidate = _sample_nni_neighbor(candidate, rng)
                walk.append(candidate.get_topology_id())
                moves += 1
        topology = candidate.get_topology_id()
        row = dict(
            attempt=attempt,
            initial_topology=topology,
            duplicate=topology in seen,
            walk=tuple(walk),
            log_likelihood=np.nan,
            accepted=False,
            search_complete=False,
            stop_reason="initial_fit_failed",
            error="",
            proposals=0,
            full_refits=1,
            proposal_limit=proposal_limit,
            refit_limit=refit_limit,
            budget_scope=None,
        )
        seen.add(topology)
        result = None
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                result = search_sequence_tree(
                    candidate,
                    prepared,
                    max_evaluations=proposal_limit,
                    max_refits=refit_limit,
                    **options,
                )
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                if not attempt:
                    raise
                row["error"] = str(exc)
        notes.extend(f"attempt {attempt}: {w.message}" for w in caught)
        if result is not None:
            for key in (
                "log_likelihood",
                "search_complete",
                "stop_reason",
                "proposals",
                "full_refits",
            ):
                row[key] = result[key]
            row["error"] = "; ".join(result["errors"])
            if (
                best is None
                or result["log_likelihood"] > best["log_likelihood"] + improvement_tol
            ):
                best, best_attempt = result, attempt
                row["accepted"] = True
        elif row["error"]:
            notes.append(f"attempt {attempt}: {row['error']}")
        if row["stop_reason"] == "max_evaluations":
            row["budget_scope"] = (
                "attempt" if proposal_limit < remaining_proposals else "total"
            )
        elif row["stop_reason"] == "max_refits":
            row["budget_scope"] = (
                "attempt" if refit_limit < remaining_refits else "total"
            )
        proposals += row["proposals"]
        refits += row["full_refits"]
        row["best_log_likelihood"] = best["log_likelihood"]
        rows.append(row)
        results.append(result)
    if rows[-1]["stop_reason"] == "max_refits" and refits >= max_refits:
        stop = "max_refits"
    elif rows[-1]["stop_reason"] == "max_evaluations" and proposals >= max_evaluations:
        stop = "max_evaluations"
    table = pd.DataFrame(rows).set_index("attempt")
    complete = len(rows) == n_perturbations + 1 and bool(table.search_complete.all())
    if not complete:
        notes.append(
            f"Perturbation search stopped: {stop}; "
            "some requested checks are incomplete."
        )
    if notes:
        warnings.warn(
            "Sequence perturbation search has warnings or incomplete attempts; "
            "returning the best verified tree. Inspect full=True reports.",
            RuntimeWarning,
            stacklevel=2,
        )
    if not full:
        return best["tree"]
    return dict(
        tree=best["tree"],
        log_likelihood=best["log_likelihood"],
        best_result=best,
        best_attempt=best_attempt,
        attempts=table,
        results=tuple(results),
        proposals=proposals,
        full_refits=refits,
        perturbation_moves=moves,
        stop_reason=stop,
        complete=complete,
        warnings=notes,
    )
