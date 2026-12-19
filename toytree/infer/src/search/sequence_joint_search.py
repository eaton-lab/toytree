"""Bounded alternating topology, branch-length, and model-parameter search."""

import copy
import warnings

import numpy as np
import pandas as pd

from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src._shared._sequence_search_config import configured_search, setting
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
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
from toytree.infer.src.search.sequence_search import (
    _search_sequence_tree,
    _validate_search_options,
    search_sequence_tree,
)
from toytree.mod._src.tree_move import _validate_move_tree
from toytree.utils import ToytreeError

__all__ = ["search_sequence_tree_joint"]


@configured_search
def search_sequence_tree_joint(
    tree,
    alignment,
    *,
    model=None,
    rate_mixture=None,
    ambiguity="likelihood",
    fit_parameters=(),
    fit_alpha=False,
    alpha_bounds=(0.05, 100.0),
    kappa_bounds=(1e-3, 1e3),
    min_frequency=1e-6,
    exchangeability_bounds=(1e-3, 1e3),
    max_cycles=5,
    max_rounds=10,
    max_evaluations=1000,
    max_refits=100,
    verify_neighbors=False,
    verify_joint_neighbors=False,
    max_length=10.0,
    max_iter=500,
    tol=1e-6,
    improvement_tol=1e-6,
    full=False,
    search_mode="standard",
):
    """Alternate selected parameter fits and bounded fixed-model NNI searches.

    search_mode="fast" uses persistent fixed-model topology stages and verified
    final fits; parameter estimation retains the existing checked optimizer.
    Explicit neighborhood audits fall back to standard mode. This opt-in mode
    can change the search trajectory and is still being validated for quality
    and speed against external inference programs.

    First jointly fit branch lengths and selected substitution parameters (and
    optionally gamma shape) on the supplied topology. Each cycle searches NNI
    topologies with that model/mixture fixed, then refits the selected parameters
    on the best returned topology. Only independently rescored improvements
    greater than improvement_tol replace the incumbent. No model family,
    category count, bootstrap support, or global optimum is inferred.

    Inputs and fit parameter/bound semantics match fit_sequence_tree. Binary
    trees require >=4 matching named tips. As in search_sequence_tree, returned
    trees are independent, unrooted, stem-free, and have internal metadata
    cleared; copied tip features remain. Wholly unknown sites are omitted from
    optimization and restored as zero scores in reports. Unselected parameters
    remain fixed. Empty fit_parameters with fit_alpha=False is permitted, but
    search_sequence_tree is the simpler interface for a fixed model.

    max_cycles bounds search/refit cycles after the initial parameter fit;
    zero performs only that initial fit. max_rounds is per topology stage.
    max_evaluations and max_refits are TOTAL proposal and full-fit budgets.
    Full fits include the initial parameter fit, each parameter-refit call,
    each topology stage's initial fit, and failed fit attempts. A fit call may
    try multiple optimizer starts/stages, each bounded by max_iter; these are
    not separate budget units. Budgets bound work, not wall time. A topology
    stage may spend the remaining allowance, leaving no final parameter refit.

    An initial failure raises. Later numerical failures warn and return the
    best verified tree/model pair, never a partially updated pair. Incomplete
    topology stages can contribute verified improvements. They may be continued
    in another cycle if total budgets remain. Returned stop_reason is
    coordinate_stall, max_cycles, max_evaluations, max_refits, or numerical_failure.
    coordinate_stall requires a completed fixed-model topology stage followed
    by a parameter fit with no accepted improvement. This is coordinate-wise
    local completion: even verify_neighbors=True does NOT jointly reestimate
    model parameters on every neighboring topology.

    verify_joint_neighbors=True additionally audits every NNI neighbor at a
    coordinate stall, jointly fitting lengths and the selected parameters from
    the same incumbent model/mixture. Each attempted neighbor consumes one
    proposal and one full fit, even if previously screened with a fixed model.
    Neighbors start with inherited lengths and use deterministic edge order.
    Verified improvements are retained even if a later audit fit fails or a
    budget ends. A complete improving audit resumes alternation; it does not
    certify the new incumbent. Only a complete nonimproving audit sets
    joint_neighborhood_verified. This certifies these numerical fits, not
    globally optimized parameters or a global topology optimum.

    By default return a ToyTree. Use full=True to retain fitted_model and
    rate_mixture, required for reproducing its likelihood, and best_fit,
    initial_fit, initial_log_likelihood, ambiguity, parameter_fits and searches
    (ordered tuples, failures as None),
    history (one row per stage), log_likelihood, fit_parameters, fit_alpha,
    cycles, proposals, full_refits, stop_reason, complete, neighborhood_verified,
    nsites, nsites_used, warnings, and errors. best_fit may be a fixed-model fit
    if a budget ends before parameter refinement; parameter_fits records which
    topologies actually received selected-parameter fits. neighborhood_verified
    is true only at coordinate_stall after a complete fixed-model neighbor audit.
    Full reports retain all stage results and can consume substantial memory.
    joint_audits contains per-audit baseline_fit, fits (failed attempts as None),
    completion/status and work counts. joint_neighborhood_verified is distinct
    from the existing fixed-model neighborhood_verified flag.
    failure_diagnostics retains stage/cycle context and any structured joint-fit
    rejection diagnostics alongside the existing error strings. Initial fit
    failures still raise with their diagnostics; no fallback exists then.
    """
    _validate_search_options(
        max_rounds, max_evaluations, max_length, max_iter, tol, improvement_tol, full
    )
    for name, value, minimum in (
        ("max_cycles", max_cycles, 0),
        ("max_refits", max_refits, 1),
    ):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer))
            or value < minimum
        ):
            raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    if not isinstance(verify_neighbors, bool):
        raise ToytreeError("verify_neighbors must be Boolean.")
    if not isinstance(verify_joint_neighbors, bool):
        raise ToytreeError("verify_joint_neighbors must be Boolean.")
    if not isinstance(fit_alpha, (bool, np.bool_)):
        raise ToytreeError("fit_alpha must be Boolean.")
    model = copy.deepcopy(_validate_tree_model(tree, model))
    _validate_move_tree(tree)
    # Validate selections once and freeze generators before repeated fits.
    selected = ModelCoordinates(
        model, fit_parameters, kappa_bounds, min_frequency, exchangeability_bounds
    ).selected
    codes, labels = _alignment(alignment, "fractional", minimum=4)
    prepared = (
        alignment
        if isinstance(alignment, PreparedAlignment)
        else PreparedAlignment(codes, labels)
    )
    context = _SequencePruning(tree, prepared, model, ambiguity, rate_mixture)
    nonempty = context.n_observed > 0
    nsites, nused = context.nsites, int(nonempty.sum())
    if not nused:
        raise ToytreeError("Search requires observed sites.")
    prepared = prepared.select_sites(nonempty)
    mixture = copy.deepcopy(context.rate_mixture)
    resolve_strategy(resolve_backend()[0])
    current = NNIState(tree.unroot()).materialize()
    options = dict(
        ambiguity=ambiguity,
        max_length=max_length,
        max_iter=max_iter,
        tol=tol,
        full=True,
    )
    parameter_options = dict(
        fit_parameters=selected,
        fit_alpha=fit_alpha,
        alpha_bounds=alpha_bounds,
        kappa_bounds=kappa_bounds,
        min_frequency=min_frequency,
        exchangeability_bounds=exchangeability_bounds,
    )
    rows, fits, searches, notes, errors = [], [], [], [], []
    failure_diagnostics = []
    audits = []
    proposals = refits = cycles = 0
    best = None

    def verify(candidate):
        """Rescore the tree and its own model as one indivisible candidate."""
        actual = sequence_tree_loglikelihood(
            candidate["tree"],
            prepared,
            model=candidate["fitted_model"],
            rate_mixture=candidate["rate_mixture"],
            ambiguity=ambiguity,
        )
        expected = candidate["log_likelihood"]
        if (
            not np.isfinite(actual)
            or not np.isfinite(expected)
            or abs(actual - expected) > 1e-6 + 1e-10 * abs(actual)
        ):
            raise ToytreeError("Alternating candidate disagrees with complete pruning.")

    def record(
        cycle,
        stage,
        candidate,
        used_proposals,
        used_refits,
        status,
        error="",
        search_complete=False,
    ):
        nonlocal best
        accepted = candidate is not None and (
            best is None
            or candidate["log_likelihood"] > best["log_likelihood"] + improvement_tol
        )
        if accepted:
            best = candidate
        rows.append(
            dict(
                cycle=cycle,
                stage=stage,
                accepted=accepted,
                status=status,
                log_likelihood=np.nan
                if candidate is None
                else candidate["log_likelihood"],
                best_log_likelihood=np.nan if best is None else best["log_likelihood"],
                proposals=used_proposals,
                full_refits=used_refits,
                search_complete=search_complete,
                error=error,
            )
        )
        return accepted

    def parameter_fit(candidate, fitted_model, rates):
        nonlocal refits
        refits += 1
        result = fit_sequence_tree(
            candidate,
            prepared,
            model=fitted_model,
            rate_mixture=rates,
            **options,
            **parameter_options,
        )
        verify(result)
        return result

    # Preflight errors and failure of the first fit must raise: no fallback exists.
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        initial = parameter_fit(current, model, mixture)
    notes.extend(str(w.message) for w in caught)
    fits.append(initial)
    record(0, "parameters", initial, 0, 1, "fitted")
    stop = "max_cycles"
    neighborhood_verified = False
    joint_neighborhood_verified = False
    numeric_errors = (ToytreeError, FloatingPointError, np.linalg.LinAlgError)
    for cycle in range(1, max_cycles + 1):
        reuse_initial = (
            setting("joint_starts") == "first_verified"
            and best is fits[-1]
            and best["solver"].get("verification", {}).get("passed", False)
        )
        if proposals >= max_evaluations or (refits >= max_refits and not reuse_initial):
            stop = "max_evaluations" if proposals >= max_evaluations else "max_refits"
            break
        cycles = cycle
        search = None
        joint_refit_results = []

        def final_joint_fit(candidate, data, **fit_options):
            """Certify topology, lengths and parameters in one final fit."""
            result = fit_sequence_tree(
                candidate, data, **fit_options, **parameter_options
            )
            verify(result)
            joint_refit_results.append(result)
            return result

        def combined_search(*args, **kwargs):
            # Keep the optional compiler lazy and retain the verified checkpoint
            # if the combined final fit fails. The inner driver charges the fit.
            from toytree.infer.src.search._sequence_fast_search import fast_search

            kwargs.pop("search_mode", None)
            return fast_search(*args, **kwargs, _final_refit=final_joint_fit)

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                search_function = (
                    _search_sequence_tree if reuse_initial else search_sequence_tree
                )
                if search_mode == "fast" and reuse_initial:
                    search_function = combined_search
                search = search_function(
                    best["tree"],
                    prepared,
                    model=best["fitted_model"],
                    rate_mixture=best["rate_mixture"],
                    max_rounds=max_rounds,
                    max_evaluations=max_evaluations - proposals,
                    max_refits=max_refits - refits,
                    verify_neighbors=verify_neighbors,
                    **({"search_mode": "fast"} if search_mode == "fast" else {}),
                    improvement_tol=improvement_tol,
                    **options,
                    **({"_initial_fit": best} if reuse_initial else {}),
                )
                # Charge completed work even if independent rescoring rejects it.
                proposals += search["proposals"]
                refits += search["full_refits"]
                verify(search["best_fit"])
            except numeric_errors as exc:
                failure_diagnostics.append(
                    dict(
                        cycle=cycle,
                        stage="topology",
                        error=str(exc),
                        diagnostics=copy.deepcopy(getattr(exc, "diagnostics", None)),
                    )
                )
                if search is None and not reuse_initial:
                    refits += 1
                errors.append(str(exc))
                record(
                    cycle,
                    "topology",
                    None,
                    0 if search is None else search["proposals"],
                    (0 if reuse_initial else 1)
                    if search is None
                    else search["full_refits"],
                    "numerical_failure",
                    str(exc),
                )
                searches.append(None)
                stop = "numerical_failure"
        notes.extend(str(w.message) for w in caught)
        if stop == "numerical_failure":
            break
        searches.append(search)
        record(
            cycle,
            "topology",
            search["best_fit"],
            search["proposals"],
            search["full_refits"],
            search["stop_reason"],
            search_complete=search["search_complete"],
            error="; ".join(search["errors"]),
        )
        if search["stop_reason"] == "numerical_failure":
            errors.extend(search["errors"])
            stop = "numerical_failure"
            break
        # A completed scan that leaves this joint fit selected has changed
        # neither its tree nor its fitted parameters. In first-verified mode
        # its existing certificate suffices; all-starts mode still explores
        # the neutral start again from the current branch lengths.
        already_joint = bool(joint_refit_results and best is joint_refit_results[-1])
        reuse = already_joint or (
            setting("joint_starts") == "first_verified"
            and best is fits[-1]
            and search["search_complete"]
            and best["solver"].get("verification", {}).get("passed", False)
        )
        if refits >= max_refits and not reuse:
            stop = "max_refits"
            break
        # Even when proposals are exhausted, use remaining fits for refinement.
        refined = None
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                if reuse:
                    # Preserve identity for next-cycle reuse of this new joint
                    # certificate; no unverified intermediate fit enters best.
                    candidate = best if already_joint else copy.deepcopy(best)
                    verify(candidate)
                    refined = candidate
                else:
                    refined = parameter_fit(
                        best["tree"], best["fitted_model"], best["rate_mixture"]
                    )
            except numeric_errors as exc:
                failure_diagnostics.append(
                    dict(
                        cycle=cycle,
                        stage="parameters",
                        error=str(exc),
                        diagnostics=copy.deepcopy(getattr(exc, "diagnostics", None)),
                    )
                )
                errors.append(str(exc))
                stop = "numerical_failure"
        notes.extend(str(w.message) for w in caught)
        fits.append(refined)
        improved = record(
            cycle,
            "parameters",
            refined,
            0,
            0 if reuse else 1,
            "numerical_failure"
            if refined is None
            else "reused_verified"
            if reuse
            else "fitted",
            errors[-1] if refined is None else "",
        )
        if refined is None:
            break
        if search["search_complete"] and not improved:
            stop = "coordinate_stall"
            neighborhood_verified = search["neighborhood_verified"]
            if not verify_joint_neighbors:
                break
            # Hold the source tree/model fixed throughout this neighborhood.
            # Updating best must not change which neighbors or starts we audit.
            baseline = best
            audit = dict(
                cycle=cycle,
                baseline_fit=baseline,
                baseline_log_likelihood=baseline["log_likelihood"],
                fits=[],
                complete=False,
                status="no_improving_joint_nni",
                proposals=0,
                full_refits=0,
            )
            audits.append(audit)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    cache = EdgeLikelihoodCache(
                        baseline["tree"],
                        prepared,
                        baseline["fitted_model"],
                        ambiguity,
                        baseline["rate_mixture"],
                    )
                    for local in cache.neighborhoods():
                        if proposals >= max_evaluations or refits >= max_refits:
                            audit["status"] = (
                                "max_evaluations"
                                if proposals >= max_evaluations
                                else "max_refits"
                            )
                            break
                        candidate = cache.materialize(local, local.start)
                        proposals += 1
                        audit["proposals"] += 1
                        audit["full_refits"] += 1
                        fitted = None
                        try:
                            fitted = parameter_fit(
                                candidate,
                                baseline["fitted_model"],
                                baseline["rate_mixture"],
                            )
                        except numeric_errors as exc:
                            failure_diagnostics.append(
                                dict(
                                    cycle=cycle,
                                    stage="joint_neighbor",
                                    error=str(exc),
                                    diagnostics=copy.deepcopy(
                                        getattr(exc, "diagnostics", None)
                                    ),
                                )
                            )
                            errors.append(str(exc))
                            audit["status"] = "numerical_failure"
                        audit["fits"].append(fitted)
                        record(
                            cycle,
                            "joint_neighbor",
                            fitted,
                            1,
                            1,
                            "fitted" if fitted is not None else "numerical_failure",
                            errors[-1] if fitted is None else "",
                        )
                        if fitted is None:
                            break
                    else:
                        audit["complete"] = True
                except numeric_errors as exc:
                    failure_diagnostics.append(
                        dict(
                            cycle=cycle,
                            stage="joint_audit",
                            error=str(exc),
                            diagnostics=copy.deepcopy(
                                getattr(exc, "diagnostics", None)
                            ),
                        )
                    )
                    errors.append(str(exc))
                    audit["status"] = "numerical_failure"
            notes.extend(str(w.message) for w in caught)
            audit["fits"] = tuple(audit["fits"])
            if not audit["complete"]:
                stop = audit["status"]
                neighborhood_verified = False
                break
            if best is baseline:
                joint_neighborhood_verified = True
                break
            audit["status"] = "improved"
            neighborhood_verified = False
            stop = "max_cycles"
        can_reuse_next = (
            setting("joint_starts") == "first_verified"
            and best is fits[-1]
            and best["solver"].get("verification", {}).get("passed", False)
        )
        if proposals >= max_evaluations or (
            refits >= max_refits and not can_reuse_next
        ):
            stop = "max_evaluations" if proposals >= max_evaluations else "max_refits"
            break
    complete = stop == "coordinate_stall"
    if not complete:
        notes.append(
            f"Alternating sequence search stopped: {stop}; "
            "returning best verified tree and model."
        )
    notes.extend(errors)
    notes = list(dict.fromkeys(notes))
    if notes:
        warnings.warn("; ".join(notes), RuntimeWarning, stacklevel=2)
    # All nested fits used the same reduced observations. Restore reports once.
    reports = [fit for fit in fits if fit is not None]
    reports.extend(fit for audit in audits for fit in audit["fits"] if fit is not None)
    for search in searches:
        if search is not None:
            reports.extend([search["initial_fit"], search["best_fit"]])
            search["nsites"], search["nsites_used"] = nsites, nused
    seen = set()
    for fit in reports:
        if id(fit) not in seen:
            scores = np.zeros(nsites)
            scores[nonempty] = np.asarray(fit["site_log_likelihoods"])
            fit["site_log_likelihoods"] = pd.Series(scores)
            seen.add(id(fit))
    if not full:
        return best["tree"]
    return dict(
        tree=best["tree"],
        fitted_model=best["fitted_model"],
        rate_mixture=best["rate_mixture"],
        log_likelihood=best["log_likelihood"],
        best_fit=best,
        initial_fit=initial,
        initial_log_likelihood=initial["log_likelihood"],
        ambiguity=ambiguity,
        parameter_fits=tuple(fits),
        searches=tuple(searches),
        history=pd.DataFrame(rows),
        fit_parameters=selected,
        fit_alpha=bool(fit_alpha),
        cycles=cycles,
        proposals=proposals,
        full_refits=refits,
        stop_reason=stop,
        complete=complete,
        neighborhood_verified=neighborhood_verified,
        joint_neighborhood_verified=joint_neighborhood_verified,
        joint_audits=tuple(audits),
        nsites=nsites,
        nsites_used=nused,
        warnings=notes,
        errors=errors,
        failure_diagnostics=tuple(failure_diagnostics),
    )
