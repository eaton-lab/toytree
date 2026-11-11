"""Explicit bounded likelihood inference and topology-search bootstrapping."""

import warnings
from collections.abc import Mapping
from copy import deepcopy
from inspect import signature

import numpy as np
import pandas as pd

from toytree.core.alignment import Alignment
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.models.site_rates import _validate_mixture
from toytree.infer.src.search.sequence_joint_search import search_sequence_tree_joint
from toytree.infer.src.search.sequence_search import _validate_search_options
from toytree.infer.src.trees._split_support import (
    map_split_support,
    validate_support_method,
)
from toytree.infer.src.workflows._result_json import (
    validate_json_file,
    write_result_json,
)
from toytree.infer.src.workflows._workflow_model import reject_owned, resolve_model
from toytree.infer.src.workflows.sequence_workflow import infer_distance_tree
from toytree.utils import ToytreeError

from ._bootstrap import bootstrap_consensus, bootstrap_rng, validate_replicates

__all__ = ["infer_likelihood_tree", "bootstrap_likelihood_tree"]


def _options(model, search_kwargs, rate_mixture=None, fixed_parameters=()):
    """Resolve owned options and reject malformed controls before resampling."""
    specification = resolve_model(
        model,
        rate_mixture,
        fixed_parameters,
    )
    model = specification.model
    mixture = specification.rate_mixture
    selected = specification.fit_parameters
    fit_alpha = specification.fit_alpha
    if search_kwargs is not None and not isinstance(search_kwargs, Mapping):
        raise ToytreeError("search_kwargs must be a mapping.")
    options = {
        k: deepcopy(v.default)
        for k, v in signature(search_sequence_tree_joint).parameters.items()
        if k not in {"tree", "alignment", "model", "full"}
    }
    supplied = dict(search_kwargs or {})
    reject_owned(supplied, "search_kwargs")
    if set(supplied) - options.keys():
        raise ToytreeError("Unknown or managed search_kwargs option.")
    options.update(deepcopy(supplied))
    options.update(rate_mixture=mixture, fit_parameters=selected, fit_alpha=fit_alpha)
    if options["search_mode"] not in ("standard", "fast"):
        raise ToytreeError("search_mode must be 'standard' or 'fast'.")
    _validate_search_options(
        *(
            options[k]
            for k in (
                "max_rounds",
                "max_evaluations",
                "max_length",
                "max_iter",
                "tol",
                "improvement_tol",
            )
        ),
        True,
    )
    for key, minimum in (("max_cycles", 0), ("max_refits", 1)):
        value = options[key]
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, np.integer))
            or value < minimum
        ):
            raise ToytreeError(f"{key} must be an integer >= {minimum}.")
    for key in ("verify_neighbors", "verify_joint_neighbors", "fit_alpha"):
        if not isinstance(options[key], bool):
            raise ToytreeError(f"{key} must be Boolean.")
    if options["ambiguity"] not in ("likelihood", "missing"):
        raise ToytreeError("Invalid ambiguity policy.")
    coordinates = ModelCoordinates(
        model,
        options["fit_parameters"],
        options["kappa_bounds"],
        options["min_frequency"],
        options["exchangeability_bounds"],
    )
    options["fit_parameters"] = coordinates.selected
    mixture = _validate_mixture(options["rate_mixture"])
    if options["fit_alpha"]:
        try:
            low, high = options["alpha_bounds"]
            valid = (
                not isinstance(low, (bool, np.bool_))
                and not isinstance(high, (bool, np.bool_))
                and 0 < low < high < np.inf
                and mixture.alpha is not None
                and len(mixture.rates) >= 2
                and low <= mixture.alpha <= high
            )
        except (ValueError, TypeError):
            valid = False
        if not valid:
            raise ToytreeError(
                "fit_alpha requires a gamma mixture and valid alpha_bounds."
            )
    return model, options, specification.settings


def _source(alignment):
    source = alignment if isinstance(alignment, Alignment) else Alignment(alignment)
    if source.nseqs < 4:
        raise ToytreeError("Likelihood topology inference requires at least four taxa.")
    return source


def _run(source, model, options):
    """Keep the starting distance workflow separate from the searched result."""
    start = infer_distance_tree(source, full=True)
    tree = start["tree"]
    resolved = any(len(n.children) > (3 if n.is_root() else 2) for n in tree)
    if resolved:
        tree = tree.mod.resolve_polytomies(dist=0, seed=0)
        warnings.warn(
            "Starting polytomies were resolved deterministically for NNI search.",
            UserWarning,
            stacklevel=3,
        )
    search = search_sequence_tree_joint(tree, source, model=model, full=True, **options)
    return start, search, resolved


def _summary(search):
    """Separate numerical verification and search stopping from global claims."""
    return dict(
        log_likelihood=search["log_likelihood"],
        verified_fit=True,
        search_complete=search["complete"],
        neighborhood_verified=search["neighborhood_verified"],
        joint_neighborhood_verified=search["joint_neighborhood_verified"],
        stop_reason=search["stop_reason"],
        proposals=search["proposals"],
        full_refits=search["full_refits"],
        global_optimum_certified=False,
    )


def infer_likelihood_tree(
    alignment,
    *,
    model="JC69",
    rate_mixture=None,
    fixed_parameters=(),
    search_kwargs=None,
    nreplicates=0,
    seed=None,
    support_method="fbp",
    on_failure="raise",
    on_incomplete="exclude",
    full=False,
    json_file=None,
):
    """Infer a bounded DNA likelihood tree from a JC69/BIONJ starting tree.

    Parameters
    ----------
    alignment : Alignment, mapping, array, or DataFrame
        Aligned DNA observations. Parse files explicitly with read_alignment.
    model : str or NucleotideModel, default="JC69"
        Model family, optionally with +G categories, or parameter starting values.
        Supported parameters are estimated unless fixed_parameters holds them fixed.
    rate_mixture : SiteRateMixture or None, default=None
        Explicit site-rate mixture. Gamma shape is estimated by default; custom
        category rates and weights stay fixed. Do not also specify +G in model.
    fixed_parameters : sequence of str or "all", default=()
        Supported model-parameter groups to hold at their starting values.
        Branch lengths remain optimized independently.
    search_kwargs : mapping or None, default=None
        Topology-search and numerical fitting controls. Each replicate receives
        the same independent work budget and original model starting values.
    nreplicates : int, default=0
        Number of alignment-column resamples. Zero disables bootstrap support.
    seed : int, numpy.random.Generator, or None, default=None
        Random source for ordered column draws. A supplied generator advances.
        Failed or excluded draws are never replaced.
    support_method : {"fbp", "tbe", "fbp,tbe"}, default="fbp"
        Exact split frequency, transfer bootstrap expectation, or both. Combined
        mode stores fbp and tbe as edge features and keeps FBP in support.
        Only accepted replicates contribute; consensus selection uses exact
        frequencies regardless of the selected support label.
    on_failure : {"raise", "report"}, default="raise"
        Raise on failed replicates, or retain records and warn about exclusions.
        Reporting requires full=True when bootstrapping is requested.
        Support is undefined when no replicates are accepted.
    on_incomplete : {"exclude", "include"}, default="exclude"
        Exclude unfinished replicate searches or admit verified budget-limited
        endpoints. Numerical-failure endpoints remain excluded.
    full : bool, default=False
        Return the complete report instead of only the independently owned tree.
    json_file : str, pathlib.Path, or None, default=None
        Atomically write the complete report, independently of full. Parent
        directories must exist. No file is written if inference raises.

    Returns
    -------
    ToyTree or dict
        The inferred tree, or the full report described below when full=True.

    Notes
    -----
    Model strings initialize frequencies uniformly, transition ratios at 2,
    exchangeabilities equally, and gamma shape at 1. JC69 has no free
    substitution groups; K80 estimates kappa, F81 base_frequencies, HKY85
    and TN93 kappa plus base_frequencies, and GTR exchangeabilities plus
    base_frequencies. TN93's kappa group contains both transition ratios.
    Gamma alpha is estimated; category count and custom mixture rates/weights
    stay fixed. fixed_parameters names any of these applicable groups or 'all'.
    Fixing model groups does not disable branch-length optimization in ML stages.

    +G means four categories; +G4, +G8, etc. set their count explicitly.
    Model controls belong at top level, not inside search_kwargs. Input model
    objects are never changed.

    The initial nonnegative distance fit is followed by search_sequence_tree_joint.
    model defaults to JC69. search_kwargs forwards numerical controls and
    total search budgets. Model,
    tree, alignment and full are managed here. At least four taxa are required.
    Starting multifurcations are resolved with zero edges and seed zero, reported
    explicitly; this arbitrary binary start is not evidence of resolution.

    Positive nreplicates runs bootstrap_likelihood_tree with the same ORIGINAL
    model/options independently in each draw. Selected parameters are reestimated;
    no fitted primary parameters leak into replicates. seed controls column draws
    only. Each primary/replicate search has its own configured work budget. The
    initial distance workflow is additional work outside those search budgets.
    An incomplete primary search returns its verified endpoint with the search's
    warning; completion is not a global-optimum certificate. Numerical initial
    failures raise even with on_failure='report'. Later failures retain the
    search report and best verified tree/model pair.

    Return an independent ToyTree or, with full=True, tree, starting (the distance
    workflow report), search, fitted_model, rate_mixture, summary, bootstrap,
    resolved_start and settings. Primary support mapping preserves its searched
    lengths/topology. Bootstrap consensus is separate. Existing infer_distance_tree
    and its distance-based support behavior are unchanged.

    Support values are proportions in [0, 1]. Tips, the root and empty-replicate
    scores remain undefined for both features.

    JSON output includes trees, model parameters, labeled diagnostics and
    bootstrap replicate reports. An existing file is replaced atomically. It uses
    schema toytree.infer.result version 1: typed records for trees (Newick and
    node features), models, mixtures, tables and arrays. Nonfinite values use
    tagged float records, keeping the file valid strict JSON. No file is written
    when inference raises. The Python return type is unchanged.
    """
    support_method = validate_support_method(support_method)
    json_path = validate_json_file(json_file)
    if not isinstance(full, bool):
        raise ToytreeError("full must be Boolean.")
    _bootstrap_controls(nreplicates, on_failure, on_incomplete, minimum=0)
    if nreplicates and on_failure == "report" and not full:
        raise ToytreeError(
            "on_failure='report' requires full=True to retain bootstrap diagnostics."
        )
    seed_settings = deepcopy(seed)
    source = _source(alignment)
    model, options, estimation_settings = _options(
        model, search_kwargs, rate_mixture, fixed_parameters
    )
    starting, search, resolved = _run(source, model, options)
    tree = search["tree"].copy()
    bootstrap = None
    if nreplicates:
        bootstrap = bootstrap_likelihood_tree(
            source,
            model=model,
            search_kwargs=search_kwargs,
            rate_mixture=options["rate_mixture"],
            fixed_parameters=fixed_parameters,
            nreplicates=nreplicates,
            seed=seed,
            support_method=support_method,
            on_failure=on_failure,
            on_incomplete=on_incomplete,
        )
        tree = map_split_support(tree, bootstrap["trees"], support_method)
    if not full and json_path is None:
        return tree
    result = dict(
        tree=tree,
        starting=starting,
        search=search,
        fitted_model=deepcopy(search["fitted_model"]),
        rate_mixture=deepcopy(search["rate_mixture"]),
        summary=_summary(search),
        bootstrap=bootstrap,
        resolved_start=resolved,
        settings=dict(
            model=deepcopy(model),
            rate_mixture=deepcopy(options["rate_mixture"]),
            fixed_parameters=estimation_settings["fixed_parameters"],
            search_kwargs=deepcopy(options),
            nreplicates=nreplicates,
            seed=seed_settings,
            support_method=support_method,
            on_failure=on_failure,
            on_incomplete=on_incomplete,
        ),
    )

    write_result_json(json_path, result)
    return result if full else tree


def _bootstrap_controls(nreplicates, on_failure, on_incomplete, minimum):
    validate_replicates(
        nreplicates, minimum, f"nreplicates must be an integer >= {minimum}."
    )
    if on_failure not in ("raise", "report"):
        raise ToytreeError("on_failure must be 'raise' or 'report'.")
    if on_incomplete not in ("exclude", "include"):
        raise ToytreeError("on_incomplete must be 'exclude' or 'include'.")


def bootstrap_likelihood_tree(
    alignment,
    *,
    model="JC69",
    rate_mixture=None,
    fixed_parameters=(),
    search_kwargs=None,
    nreplicates=100,
    seed=None,
    support_method="fbp",
    on_failure="raise",
    on_incomplete="exclude",
    min_freq=0.5,
):
    """Resample sites and rebuild/refit/search each DNA tree independently.

    Parameters
    ----------
    alignment : Alignment, mapping, array, or DataFrame
        Aligned DNA observations. Parse files explicitly with read_alignment.
    model : str or NucleotideModel, default="JC69"
        Model family, optionally with +G categories, or parameter starting values.
        Supported parameters are estimated unless fixed_parameters holds them fixed.
    rate_mixture : SiteRateMixture or None, default=None
        Explicit site-rate mixture. Gamma shape is estimated by default; custom
        category rates and weights stay fixed. Do not also specify +G in model.
    fixed_parameters : sequence of str or "all", default=()
        Supported model-parameter groups to hold at their starting values.
        Branch lengths remain optimized independently.
    search_kwargs : mapping or None, default=None
        Topology-search and numerical fitting controls. Each replicate receives
        the same independent work budget and original model starting values.
    nreplicates : int, default=100
        Number of alignment-column resamples. Must be positive.
    seed : int, numpy.random.Generator, or None, default=None
        Random source for ordered column draws. A supplied generator advances.
        Failed or excluded draws are never replaced.
    support_method : {"fbp", "tbe", "fbp,tbe"}, default="fbp"
        Exact split frequency, transfer bootstrap expectation, or both. Combined
        mode stores fbp and tbe as edge features and keeps FBP in support.
        Only accepted replicates contribute; consensus selection uses exact
        frequencies regardless of the selected support label.
    on_failure : {"raise", "report"}, default="raise"
        Raise on failed replicates, or retain records and warn about exclusions.
        Support is undefined when no replicates are accepted.
    on_incomplete : {"exclude", "include"}, default="exclude"
        Exclude unfinished replicate searches or admit verified budget-limited
        endpoints. Numerical-failure endpoints remain excluded.
    min_freq : float, default=0.5
        Inclusive exact-frequency threshold for consensus topology selection.

    Returns
    -------
    dict
        Accepted replicate trees, consensus, per-draw records and support accounting.

    Notes
    -----
    Default support is Felsenstein bootstrap proportion (FBP): the fraction of accepted
    replicate trees containing exactly the same unrooted split, counted at most
    once per replicate. Root placement and branch lengths do not affect matches.
    Values are proportions in [0, 1], not percentages. Excluded replicates do not
    enter the denominator; no accepted replicates means undefined support.
    TBE gives partial credit to near-matching splits. Tips and the root have no
    inferred split support. The returned support_method identifies the measure.

    model (DNA family, optional +G category suffix, or NucleotideModel),
    rate_mixture, and fixed_parameters follow infer_likelihood_tree. All
    supported groups are estimated by default. Each draw starts from the
    original supplied values; no all-site estimate is reused as a fixed model.
    estimation_settings reports this resolved intent.

    Search settings and original model match infer_likelihood_tree. The number
    and order of column draws match NumPy integers(0, nsites, size=nsites); failures
    never trigger replacement draws. Assumes exchangeable sites, not blocks/loci.
    By default incomplete endpoints are excluded; on_incomplete='include' accepts
    verified budget-limited endpoints but never a numerical_failure endpoint.
    on_failure='raise' collects then raises with the complete report attached as
    exception.diagnostics. 'report' retains failures and warns. Support is
    conditional on accepted replicates, which may include incomplete endpoints
    only under the explicit policy. All excluded means undefined support and no
    consensus. Incomplete search support is not fully searched ML bootstrap.

    Return consensus (unit drawing lengths), trees (accepted), replicates table,
    searches (all returned search reports, including excluded), counts, support
    denominator and conditionality flags. Replicate warnings, model estimates,
    budgets and stopping reasons remain inspectable. No global optimum or model
    family is selected. Output may be large for many replicates.
    """
    support_method = validate_support_method(support_method)
    _bootstrap_controls(nreplicates, on_failure, on_incomplete, minimum=1)
    if (
        isinstance(min_freq, (bool, np.bool_))
        or not isinstance(min_freq, (int, float))
        or not np.isfinite(min_freq)
        or not 0 <= min_freq <= 1
    ):
        raise ToytreeError("min_freq must lie in [0, 1].")
    source = _source(alignment)
    model, options, estimation_settings = _options(
        model, search_kwargs, rate_mixture, fixed_parameters
    )
    rng = bootstrap_rng(seed)
    trees, rows, searches = [], [], []
    for rep in range(int(nreplicates)):
        columns = rng.integers(0, source.nsites, size=source.nsites)
        tree, search, row = _likelihood_replicate(
            source, columns, model, options, on_incomplete, rep
        )
        if tree is not None:
            trees.append(tree)
        searches.append(search)
        rows.append(row)
    failed = int(nreplicates) - len(trees)
    report = dict(
        consensus=bootstrap_consensus(trees, min_freq, support_method),
        trees=trees,
        searches=tuple(searches),
        replicates=pd.DataFrame(rows),
        n_requested=int(nreplicates),
        n_successful=len(trees),
        n_failed=failed,
        support_method=support_method,
        support_denominator=len(trees),
        support_conditional_on_success=bool(failed),
        includes_incomplete=any(
            r["success"] and not r["search_complete"] for r in rows
        ),
        on_incomplete=on_incomplete,
        estimation_settings=estimation_settings,
        min_freq=min_freq,
    )
    if failed and on_failure == "raise":
        exc = ToytreeError(
            f"{failed}/{nreplicates} likelihood bootstrap replicates "
            "failed or were excluded."
        )
        exc.diagnostics = report
        raise exc
    if failed or report["includes_incomplete"]:
        warnings.warn(
            "Likelihood bootstrap has excluded or incomplete replicates; "
            "inspect its report.",
            UserWarning,
            stacklevel=2,
        )
    return report


def _likelihood_replicate(source, columns, model, options, on_incomplete, replicate):
    """Run one draw; numerical and completion acceptance remain ML-specific."""
    error, search, accepted = "", None, False
    tree = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            _, search, _ = _run(
                source.select_sites(columns), deepcopy(model), deepcopy(options)
            )
            if search["stop_reason"] == "numerical_failure":
                error = "; ".join(search["errors"]) or "Numerical search failure."
            elif not search["complete"] and on_incomplete == "exclude":
                error = "Incomplete search excluded by policy."
            else:
                accepted = True
                tree = search["tree"].copy()
        except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            error = str(exc)
    row = dict(
        replicate=replicate,
        success=accepted,
        error=error,
        search_complete=bool(search and search["complete"]),
        stop_reason=search["stop_reason"] if search else "failed",
        log_likelihood=search["log_likelihood"] if search else np.nan,
        warnings=tuple(str(w.message) for w in caught),
    )
    return tree, search, row
