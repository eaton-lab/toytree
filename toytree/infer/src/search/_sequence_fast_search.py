"""Private persistent fixed-model search with a separately verified checkpoint."""

import copy
import warnings
from dataclasses import replace

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src._shared._sequence_search_config import (
    SearchConfig,
    search_configuration,
)
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import (
    _SequencePruning,
    _validate_tree_model,
    fit_sequence_tree,
    sequence_tree_loglikelihood,
)
from toytree.infer.src.search._nni_state import NNIState
from toytree.infer.src.search._sequence_fast_local import refine_local
from toytree.infer.src.search._sequence_fast_sweep import CacheSweep
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.search._sequence_nni_batch import compatible_proposals
from toytree.mod._src.tree_move import _validate_move_tree
from toytree.utils import ToytreeError


class _RejectMove(Exception):
    """Control flow for a valid but nonimproving joint proposal."""


def fast_search(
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
    _initial_fit=None,
    _final_refit=None,
):
    """Keep exploratory state separate from the independently verified return value.

    Explicit neighborhood audits are handled by the standard search route until
    the fast driver has an equivalent audited continuation. This private entry
    rejects that request rather than quietly weakening its meaning.
    """
    from toytree.infer.src.search.sequence_search import _validate_search_options

    if _final_refit is not None and (
        _initial_fit is None or not callable(_final_refit)
    ):
        raise ToytreeError("A final joint refitter requires a verified initial fit.")

    _validate_search_options(
        max_rounds, max_evaluations, max_length, max_iter, tol, improvement_tol, full
    )
    if not isinstance(verify_neighbors, bool):
        raise ToytreeError("verify_neighbors must be Boolean.")
    if verify_neighbors:
        raise ToytreeError(
            "Fast search must route explicit audits through standard search."
        )
    if max_refits is not None and (
        isinstance(max_refits, (bool, np.bool_))
        or not isinstance(max_refits, (int, np.integer))
        or max_refits < (0 if _initial_fit is not None else 1)
    ):
        raise ToytreeError("max_refits must be a positive integer or None.")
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
    if not nused:
        raise ToytreeError("Search requires observed sites.")
    prepared = prepared.select_sites(nonempty)
    # Validation only needed the masks/mixture, not a retained pruning workspace.
    del context
    current = NNIState(tree.unroot()).materialize()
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
    refits = checks = 0
    config = SearchConfig.current()

    def refit(candidate):
        nonlocal refits
        refits += 1
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                return (fit_sequence_tree if _final_refit is None else _final_refit)(
                    candidate, prepared, **options
                )
            finally:
                notes.extend(str(item.message) for item in caught)

    def verify(fit):
        nonlocal checks
        checks += 1
        # Use the reference pruning backend independently of the search kernels.
        with search_configuration(replace(config, pruning_backend="numpy")):
            actual = sequence_tree_loglikelihood(
                fit["tree"],
                prepared,
                model=model if _final_refit is None else fit["fitted_model"],
                rate_mixture=mixture if _final_refit is None else fit["rate_mixture"],
                ambiguity=ambiguity,
            )
        expected = fit["log_likelihood"]
        if (
            not np.isfinite(actual)
            or not np.isfinite(expected)
            or abs(actual - expected) > 1e-6 + 1e-10 * abs(actual)
        ):
            raise ToytreeError("Final likelihood disagrees with independent pruning.")
        return actual

    if _initial_fit is None:
        initial = checkpoint = refit(current)
    else:
        if not _initial_fit["solver"].get("verification", {}).get("passed", False):
            raise ToytreeError("Initial joint fit lacks a verification certificate.")
        initial = checkpoint = copy.deepcopy(_initial_fit)
        checkpoint["tree"] = current
    verify(checkpoint)
    attempted = local_evaluations = sweep_evaluations = rounds = accepted = 0
    cached_checks = 0
    final_passed = True
    fallback = False
    stop = "max_rounds"
    cache = worker = None
    local = proposals = batch = candidates = group = None
    score = checkpoint["log_likelihood"]
    numeric_errors = (ToytreeError, FloatingPointError, np.linalg.LinAlgError)
    for round_id in range(1, max_rounds + 1):
        if attempted >= max_evaluations:
            stop = "max_evaluations"
            break
        # Reserve one full fit for certification before exploring any new state.
        if max_refits is not None and refits >= max_refits:
            stop = "max_refits"
            break
        rounds += 1
        try:
            if cache is None:
                cache = EdgeLikelihoodCache(
                    checkpoint["tree"],
                    prepared,
                    model,
                    ambiguity,
                    mixture,
                    backend="numba",
                )
            proposals = []
            round_start = attempted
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
                    lengths, value, _ = refine_local(local, max_length, score)
                except numeric_errors as exc:
                    row.update(status="failed", error=str(exc))
                    raise
                finally:
                    local_evaluations += local.evaluations
                row["local_log_likelihood"] = value
                if value > score + improvement_tol:
                    proposals.append((value, local, lengths, row))
            batch = compatible_proposals(proposals, shared_flanks=True)
            candidates = ([batch] if len(batch) > 1 else []) + [
                [item] for item in sorted(proposals, key=lambda item: -item[0])
            ]
            improved = False
            for group in candidates:
                try:
                    with cache.trial_moves(
                        [(item[1], item[2]) for item in group],
                        commit=True,
                        shared_flanks=True,
                    ):
                        local = group[0][1]
                        value = float(
                            cache.edge_loglikelihood(local.u, local.v) @ cache.counts
                        )
                        cached_checks += 1
                        if not np.isfinite(value):
                            raise ToytreeError("Combined NNI likelihood is not finite.")
                        if value <= score + improvement_tol:
                            raise _RejectMove
                    score = value
                    accepted += len(group)
                    improved = True
                    for _, _, _, row in group:
                        row.update(
                            accepted=True,
                            status="intermediate_batch"
                            if len(group) > 1
                            else "intermediate",
                            verified_log_likelihood=np.nan,
                        )
                    try:
                        if worker is None:
                            worker = CacheSweep(cache)
                        report = worker.refine(max_length)
                    except numeric_errors as exc:
                        sweep_evaluations += getattr(exc, "evaluations", 0)
                        raise
                    sweep_evaluations += report["evaluations"]
                    if report["log_likelihood"] < score - 1e-6:
                        raise ToytreeError(
                            "Global refinement reduced the candidate likelihood."
                        )
                    score = report["log_likelihood"]
                    break
                except _RejectMove:
                    continue
            if not improved and attempted - round_start == 2 * (tree.ntips - 3):
                stop = "no_improving_nni"
                break
            if attempted >= max_evaluations:
                stop = "max_evaluations"
                break
        except numeric_errors as exc:
            errors.append(str(exc))
            stop = "numerical_failure"
            break
    if accepted:
        # Intermediate trees never replace the separately owned checkpoint.
        try:
            candidate = cache.materialize()
            # Proposals also own the cache. Release every exploratory owner before
            # allocating the independent final fitter's likelihood workspaces.
            local = proposals = batch = candidates = group = None
            cache = worker = None
            fit = refit(candidate)
            if _final_refit is not None and not fit["solver"].get(
                "verification", {}
            ).get("passed", False):
                raise ToytreeError("The final joint refitter did not certify its fit.")
            value = verify(fit)
            if value < score - 1e-6 or value < checkpoint["log_likelihood"]:
                raise ToytreeError("Final certification reduced the search likelihood.")
            if stop == "no_improving_nni" and (
                _final_refit is not None or value > score + improvement_tol
            ):
                # Changed lengths or model parameters require a fresh scan.
                stop = "final_refinement"
            checkpoint = fit
        except numeric_errors as exc:
            final_passed = False
            fallback = True
            for row in rows:
                if row["accepted"]:
                    row.update(accepted=False, status="discarded_checkpoint")
            errors.append(str(exc))
            stop = "numerical_failure"
            notes.append(
                "Final certification failed; returning the initial verified checkpoint."
            )
    complete = stop == "no_improving_nni" and final_passed
    if not complete:
        notes.append(
            f"Sequence topology search stopped: {stop}; returning best verified tree."
        )
    notes = list(dict.fromkeys(notes))
    if notes:
        warnings.warn("; ".join(notes), RuntimeWarning, stacklevel=2)
    if not full:
        return checkpoint["tree"]
    for fit in (initial,) if initial is checkpoint else (initial, checkpoint):
        sites = np.zeros(ninput)
        sites[nonempty] = np.asarray(fit["site_log_likelihoods"])
        fit["site_log_likelihoods"] = pd.Series(sites)
    return dict(
        tree=checkpoint["tree"],
        initial_fit=initial,
        best_fit=checkpoint,
        log_likelihood=checkpoint["log_likelihood"],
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
        neighborhood_verified=False,
        full_refits=refits,
        rounds=rounds,
        proposals=attempted,
        accepted_moves=0 if fallback else accepted,
        local_likelihood_evaluations=local_evaluations,
        full_likelihood_checks=checks,
        errors=errors,
        warnings=notes,
        fast_diagnostics=dict(
            configuration=config.to_dict(),
            shared_batch_flanks=True,
            global_coordinate_evaluations=sweep_evaluations,
            cached_tree_checks=cached_checks,
            final_certification_passed=final_passed,
            returned_checkpoint=fallback,
            intermediate_moves=accepted,
        ),
    )
