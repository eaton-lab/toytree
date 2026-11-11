"""Bounded deterministic NNI likelihood search with a fixed reversible model."""

import copy
import warnings
from numbers import Real

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src._shared._sequence_search_config import configured_search
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import (
    _SequencePruning,
    _validate_tree_model,
    fit_sequence_tree,
    sequence_tree_loglikelihood,
)
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_backend import (
    resolve_backend,
    resolve_strategy,
)
from toytree.infer.src.search._sequence_nni_batch import (
    batching_enabled,
    compatible_proposals,
)
from toytree.mod._src.tree_move import _validate_move_tree
from toytree.utils import ToytreeError

__all__ = ["search_sequence_tree"]


def _validate_search_options(
    max_rounds,
    max_evaluations,
    max_length,
    max_iter,
    tol,
    improvement_tol,
    full,
):
    """Validate shared search controls before starting numerical work."""
    for name, value, minimum in (
        ("max_rounds", max_rounds, 0),
        ("max_evaluations", max_evaluations, 0),
        ("max_iter", max_iter, 1),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer))
            or value < minimum
        ):
            raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    for name, value in (
        ("max_length", max_length),
        ("tol", tol),
        ("improvement_tol", improvement_tol),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Real)
            or not np.isfinite(value)
            or value <= 0
        ):
            raise ToytreeError(f"{name} must be finite and positive.")
    if not isinstance(full, bool):
        raise ToytreeError("full must be Boolean.")


@configured_search
def search_sequence_tree(
    tree,
    alignment,
    *,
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
    verify_neighbors=False,
    max_refits=None,
    search_mode="standard",
):
    """Search binary unrooted relationships using bounded NNI proposals.

    The supplied substitution model and rate mixture remain fixed. Initially
    fit all observable branch lengths. Each round optimizes five lengths around
    each NNI edge using scaled directional messages. Try locally improving
    proposals in descending likelihood order, verify each with complete pruning,
    and refit all lengths before accepting the first verified improvement.

    Parameters
    ----------
    tree: ToyTree
        Binary starting tree with at least four uniquely named tips. A binary
        drawing root is suppressed. The returned tree is unrooted, has no stem,
        and clears internal metadata (including names/support). Tip features
        are copied. Input data are unchanged; indexing can change.
    alignment: Alignment or supported sequence input
        Exactly the same named taxa as the tree. Observation semantics match
        sequence_tree_loglikelihood. Wholly unknown columns are excluded during
        optimization and restored as zero scores in full fit reports.
    model, rate_mixture, ambiguity:
        Fixed model, fixed site-rate mixture, and likelihood observation policy.
    max_rounds: int
        Maximum neighborhood scans, including scans accepting a move (>= 0).
    max_evaluations: int
        Maximum NNI proposals attempted (>= 0), not optimizer function calls.
        A partial final scan may accept its best verified improvement.
    max_length, max_iter, tol:
        Branch-length bound and optimization controls from fit_sequence_tree.
    improvement_tol: float
        Minimum absolute increase in total log likelihood to accept (> 0).
    verify_neighbors: bool
        When a complete local scan stalls, fully refit every neighbor before
        declaring completion. Default False preserves the faster local screen.
        Refits start from locally optimized lengths and remain numerical fits,
        not proofs of globally optimal branch lengths.
    max_refits: int or None
        Total full branch fits allowed, including the initial fit and failed
        attempts. None imposes no additional limit. Audits reuse existing local
        proposals rather than counting them twice. Optimizer work is separately
        bounded by max_iter. An incomplete audit cannot certify its endpoint.
    search_mode: str
        "standard" preserves the existing checked search. "fast" opts into
        persistent array state and bounded intermediate coordinate refinement;
        only the final independently verified fit is returned. Final failure
        returns the initial verified checkpoint. Requires optional Numba;
        missing acceleration or explicit neighborhood audits fall back to
        standard search with a warning and full-result configuration metadata.
        Fast search can follow a different trajectory and remains experimental.
    full: bool
        Return a dictionary with tree, initial/best fits, history, counts,
        warnings, errors, and stop_reason instead of only the fitted tree.

    Notes
    -----
    Stop reasons are no_improving_nni, max_rounds, max_evaluations, and
    numerical_failure, max_refits, and no_improving_refitted_nni. The last
    indicates a complete refitted-neighbor check. Only the first means a
    complete scan found no improving
    proposal under this local optimization procedure. This is not a guarantee
    of globally optimal topology or even globally refitted neighborhood scores.
    Budget exhaustion and numerical failure warn and return the best verified
    result; failure of the initial fit raises. No support values are inferred.
    Cache memory grows with edges, distinct patterns, and rate categories.
    Setting TOYTREE_NNI_BATCHING=compatible opts into greedy disjoint six-node
    move batches. Each combined tree is scored and fully refitted before
    acceptance; failed batches fall back to single moves within the remaining
    budget. Default off retains one accepted move per round. Batching can change
    the search trajectory. History rows marked accepted_batch share the combined
    tree's verified/refitted scores; accepted_moves counts component moves, while
    full_refits counts actual fits, not rows. Local gains are never added together.
    """
    return _search_sequence_tree(
        tree,
        alignment,
        model=model,
        rate_mixture=rate_mixture,
        ambiguity=ambiguity,
        max_rounds=max_rounds,
        max_evaluations=max_evaluations,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        improvement_tol=improvement_tol,
        full=full,
        verify_neighbors=verify_neighbors,
        max_refits=max_refits,
        search_mode=search_mode,
    )


def _search_sequence_tree(
    tree,
    alignment,
    *,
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
    verify_neighbors=False,
    max_refits=None,
    search_mode="standard",
    _initial_fit=None,
):
    """Search internally, optionally starting from a certified joint fit."""
    if search_mode == "fast":
        from toytree.infer.src.search._sequence_fast_search import fast_search

        return fast_search(
            tree,
            alignment,
            model=model,
            rate_mixture=rate_mixture,
            ambiguity=ambiguity,
            max_rounds=max_rounds,
            max_evaluations=max_evaluations,
            max_length=max_length,
            max_iter=max_iter,
            tol=tol,
            improvement_tol=improvement_tol,
            full=full,
            verify_neighbors=verify_neighbors,
            max_refits=max_refits,
            _initial_fit=_initial_fit,
        )
    _validate_search_options(
        max_rounds,
        max_evaluations,
        max_length,
        max_iter,
        tol,
        improvement_tol,
        full,
    )
    if not isinstance(verify_neighbors, bool):
        raise ToytreeError("verify_neighbors must be Boolean.")
    if max_refits is not None and (
        isinstance(max_refits, (bool, np.bool_))
        or not isinstance(max_refits, (int, np.integer))
        or max_refits < (0 if _initial_fit is not None else 1)
    ):
        raise ToytreeError("max_refits must be a positive integer or None.")
    batch_moves = batching_enabled()
    resolve_strategy(resolve_backend()[0])
    model = copy.deepcopy(_validate_tree_model(tree, model))
    _validate_move_tree(tree)
    codes, labels = _alignment(alignment, "fractional", minimum=4)
    prepared = (
        alignment
        if isinstance(alignment, PreparedAlignment)
        else PreparedAlignment(codes, labels)
    )
    context = _SequencePruning(tree, prepared, model, ambiguity, rate_mixture)
    mixture = copy.deepcopy(context.rate_mixture)
    nonempty = context.n_observed > 0
    ninput, nused = context.nsites, int(nonempty.sum())
    if nused == 0:
        raise ToytreeError("Search requires observed sites.")
    prepared = prepared.select_sites(nonempty)
    current = tree.unroot()
    current = NNIState(current).materialize()
    options = dict(
        model=model,
        rate_mixture=mixture,
        ambiguity=ambiguity,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        full=True,
    )
    notes, errors, rows = [], [], []

    refits = 0

    def refit(candidate):
        nonlocal refits
        refits += 1
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                return fit_sequence_tree(candidate, prepared, **options)
            finally:
                notes.extend(str(w.message) for w in caught)

    def verify(candidate, expected):
        actual = sequence_tree_loglikelihood(
            candidate, prepared, model=model, rate_mixture=mixture, ambiguity=ambiguity
        )
        if (
            not np.isfinite(actual)
            or not np.isfinite(expected)
            or abs(actual - expected) > 1e-6 + 1e-10 * abs(actual)
        ):
            raise ToytreeError(
                "Cached/refitted likelihood disagrees with complete pruning."
            )
        return actual

    if _initial_fit is None:
        initial = best = refit(current)
    else:
        if not _initial_fit["solver"].get("verification", {}).get("passed", False):
            raise ToytreeError("Initial joint fit lacks a verification certificate.")
        initial = best = copy.deepcopy(_initial_fit)
        best["tree"] = current.copy()
    verify(best["tree"], best["log_likelihood"])
    attempted = evaluations = checks = accepted = rounds = 0
    stop = "max_rounds"
    for round_id in range(1, max_rounds + 1):
        if attempted >= max_evaluations:
            stop = "max_evaluations"
            break
        rounds += 1
        try:
            cache = EdgeLikelihoodCache(
                best["tree"], prepared, model, ambiguity, mixture
            )
        except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            errors.append(str(exc))
            stop = "numerical_failure"
            break
        proposals = []
        neighbors = []
        round_start = attempted
        failed = False
        for local in cache.neighborhoods():
            if attempted >= max_evaluations:
                break
            attempted += 1
            row = dict(
                round=round_id,
                edge=(local.u, local.v),
                order=local.order,
                local_log_likelihood=np.nan,
                verified_log_likelihood=np.nan,
                refitted_log_likelihood=np.nan,
                accepted=False,
                status="evaluated",
                error="",
            )
            rows.append(row)
            try:
                lengths, score = local.fit(max_length, max_iter, tol)
                neighbors.append((score, local, lengths, row))
                row["local_log_likelihood"] = score
                if getattr(local, "screened", False):
                    row["status"] = "screened"
                if score > best["log_likelihood"] + improvement_tol:
                    proposals.append((score, local, lengths, row))
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                row.update(status="failed", error=str(exc))
                errors.append(str(exc))
                failed = True
            evaluations += local.evaluations
            if failed:
                break
        if failed:
            stop = "numerical_failure"
            break
        improved = False
        batch = compatible_proposals(proposals) if batch_moves else []
        if len(batch) > 1 and (max_refits is None or refits < max_refits):
            try:
                candidate = cache.materialize_batch(
                    [(item[1], item[2]) for item in batch]
                )
                # Disjoint edits are NOT independent likelihood increments.
                # Score their actual combined tree, never the sum of local gains.
                checks += 1
                combined = sequence_tree_loglikelihood(
                    candidate,
                    prepared,
                    model=model,
                    rate_mixture=mixture,
                    ambiguity=ambiguity,
                )
                if not np.isfinite(combined):
                    raise ToytreeError("Combined NNI likelihood is not finite.")
                if combined > best["log_likelihood"] + improvement_tol:
                    fit = refit(candidate)
                    checks += 1
                    exact = verify(fit["tree"], fit["log_likelihood"])
                    if exact < combined - 1e-6:
                        raise ToytreeError(
                            "Batch refit reduced the candidate likelihood."
                        )
                    if exact > best["log_likelihood"] + improvement_tol:
                        best = fit
                        accepted += len(batch)
                        improved = True
                        for _, _, _, row in batch:
                            row.update(
                                accepted=True,
                                status="accepted_batch",
                                verified_log_likelihood=combined,
                                refitted_log_likelihood=exact,
                            )
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                # State transactions have already rolled back. Retry ordinary
                # single moves if budget remains; never accept an unchecked batch.
                notes.append(
                    f"NNI batch in round {round_id} ({len(batch)} moves) discarded; "
                    "using single moves if budget permits: " + str(exc)
                )
        for score, local, lengths, row in (
            [] if improved else sorted(proposals, key=lambda x: -x[0])
        ):
            if max_refits is not None and refits >= max_refits:
                break
            try:
                candidate = cache.materialize(local, lengths)
                checks += 1
                row["verified_log_likelihood"] = verify(candidate, score)
                fit = refit(candidate)
                checks += 1
                exact = verify(fit["tree"], fit["log_likelihood"])
                row["refitted_log_likelihood"] = exact
                if exact < score - 1e-6:
                    raise ToytreeError(
                        "Full refit reduced the verified candidate likelihood."
                    )
                if exact > best["log_likelihood"] + improvement_tol:
                    best = fit
                    row.update(accepted=True, status="accepted")
                    accepted += 1
                    improved = True
                    break
            except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                row.update(status="failed", error=str(exc))
                errors.append(str(exc))
                failed = True
                break
        if failed:
            stop = "numerical_failure"
            break
        complete_scan = attempted - round_start == 2 * (tree.ntips - 3)
        if not improved and complete_scan and verify_neighbors:
            # A local screen is not a full-neighborhood test. Refit every
            # previously screened-out neighbor before claiming completion.
            audit_best = None
            for score, local, lengths, row in neighbors:
                if np.isfinite(row["refitted_log_likelihood"]):
                    continue
                if max_refits is not None and refits >= max_refits:
                    break
                try:
                    candidate = cache.materialize(local, lengths)
                    checks += 1
                    row["verified_log_likelihood"] = verify(candidate, score)
                    fit = refit(candidate)
                    checks += 1
                    exact = verify(fit["tree"], fit["log_likelihood"])
                    row.update(refitted_log_likelihood=exact, status="audited")
                    if exact < score - 1e-6:
                        raise ToytreeError(
                            "Full refit reduced the verified candidate likelihood."
                        )
                    if exact > best["log_likelihood"] + improvement_tol and (
                        audit_best is None or exact > audit_best[0]["log_likelihood"]
                    ):
                        audit_best = (fit, row)
                except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
                    row.update(status="failed", error=str(exc))
                    errors.append(str(exc))
                    failed = True
                    break
            if audit_best is not None:
                best, row = audit_best
                row.update(accepted=True, status="audit_accepted")
                accepted += 1
                improved = True
            if failed:
                stop = "numerical_failure"
                break
            audit_complete = all(
                np.isfinite(row["refitted_log_likelihood"])
                for _, _, _, row in neighbors
            )
            if not improved and audit_complete:
                stop = "no_improving_refitted_nni"
                break
        elif not improved and complete_scan and not proposals:
            stop = "no_improving_nni"
            break
        elif (
            not improved
            and complete_scan
            and all(
                np.isfinite(row["refitted_log_likelihood"])
                for _, _, _, row in proposals
            )
        ):
            stop = "no_improving_nni"
            break
        if improved:
            cache.invalidate()
        if max_refits is not None and refits >= max_refits:
            stop = "max_refits"
            break
        if attempted >= max_evaluations:
            stop = "max_evaluations"
            break
    complete = stop in ("no_improving_nni", "no_improving_refitted_nni")
    if not complete:
        notes.append(
            f"Sequence topology search stopped: {stop}; returning best verified tree."
        )
    notes = list(dict.fromkeys(notes))
    if notes:
        warnings.warn("; ".join(notes), RuntimeWarning, stacklevel=2)
    if not full:
        return best["tree"]
    # Restore the original site positions without making unknown padding affect fits.
    for fit in (initial,) if initial is best else (initial, best):
        scores = np.zeros(ninput)
        scores[nonempty] = np.asarray(fit["site_log_likelihoods"])
        fit["site_log_likelihoods"] = pd.Series(scores)
    return dict(
        tree=best["tree"],
        initial_fit=initial,
        best_fit=best,
        log_likelihood=best["log_likelihood"],
        initial_log_likelihood=initial["log_likelihood"],
        model=model,
        rate_mixture=mixture,
        ambiguity=ambiguity,
        nsites=ninput,
        nsites_used=nused,
        history=pd.DataFrame(
            rows,
            columns=[
                "round",
                "edge",
                "order",
                "local_log_likelihood",
                "verified_log_likelihood",
                "refitted_log_likelihood",
                "accepted",
                "status",
                "error",
            ],
        ),
        stop_reason=stop,
        search_complete=complete,
        neighborhood_verified=stop == "no_improving_refitted_nni",
        full_refits=refits,
        rounds=rounds,
        proposals=attempted,
        accepted_moves=accepted,
        local_likelihood_evaluations=evaluations,
        full_likelihood_checks=checks + 1,
        errors=errors,
        warnings=notes,
    )
