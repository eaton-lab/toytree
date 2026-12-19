"""Composable sequence-to-tree workflow with explicit stage diagnostics."""

import warnings
from collections.abc import Mapping
from copy import deepcopy
from inspect import signature

from toytree.core.alignment import Alignment
from toytree.infer.src.distance._distance_inference import (
    ValidatedDistances,
    validate_matrix,
)
from toytree.infer.src.distance.bionj import matrix_to_bionj
from toytree.infer.src.distance.distance_diagnostics import distance_tree_diagnostics
from toytree.infer.src.distance.distance_fit import fit_distance_tree
from toytree.infer.src.distance.neighbor_joining import matrix_to_nj
from toytree.infer.src.distance.sequence_distance import sequence_distance_matrix
from toytree.infer.src.distance.sequence_likelihood import sequence_distance_matrix_ml
from toytree.infer.src.likelihood.sequence_tree import fit_sequence_tree
from toytree.infer.src.trees._split_support import (
    map_split_support,
    validate_support_method,
)
from toytree.infer.src.workflows._result_json import (
    validate_json_file,
    write_result_json,
)
from toytree.infer.src.workflows._workflow_model import (
    MODEL_KEYS,
    reject_owned,
    require_ml_controls,
    resolve_model,
    shared_ml_distances,
)
from toytree.infer.src.workflows.sequence_bootstrap import bootstrap_distance_tree
from toytree.utils import ToytreeError

from ._bootstrap import validate_replicates

__all__ = ["infer_distance_tree"]


def infer_distance_tree(
    alignment,
    *,
    method="bionj",
    distance_method="correction",
    distance_kwargs=None,
    branch_lengths="distance",
    model="JC69",
    rate_mixture=None,
    fixed_parameters=(),
    fit_kwargs=None,
    nreplicates=0,
    seed=None,
    support_method="fbp",
    on_failure="raise",
    full=False,
    json_file=None,
):
    """Infer an unrooted NJ/BIONJ tree, optionally refining lengths and support.

    Parameters
    ----------
    alignment : Alignment, mapping, array, or DataFrame
        Aligned DNA observations. Parse files explicitly with read_alignment.
    method : {"nj", "bionj"}, default="bionj"
        Joining method used for distance-inferred topologies.
    distance_method : {"correction", "likelihood"}, default="correction"
        Use analytical distances, or estimate a shared model on a preliminary
        tree before calculating pairwise likelihood distances.
    distance_kwargs : mapping or None, default=None
        Distance-estimator options. Analytical corrections accept their model
        name here; ML model controls belong in the top-level arguments.
    branch_lengths : {"distance", "joining", "likelihood"}, default="distance"
        Fit nonnegative distance lengths, retain raw joining lengths, or jointly
        refine lengths and selected model parameters on the distance topology.
    model : str or NucleotideModel, default="JC69"
        Model family, optionally with +G categories, or parameter starting values.
        Supported parameters are estimated unless fixed_parameters holds them fixed.
    rate_mixture : SiteRateMixture or None, default=None
        Explicit site-rate mixture. Gamma shape is estimated by default; custom
        category rates and weights stay fixed. Do not also specify +G in model.
    fixed_parameters : sequence of str or "all", default=()
        Supported model-parameter groups to hold at their starting values.
        Branch lengths remain optimized independently.
    fit_kwargs : mapping or None, default=None
        Numerical controls for shared-model or final-topology likelihood fitting.
        Model specification and parameter selection belong at top level.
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
        Reporting requires full=True. All failed means undefined support.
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
    Defaults to JC69 corrected distances, BIONJ, and nonnegative least squares.
    Existing alignment inputs and Alignment objects are accepted. Read files
    explicitly with read_alignment. At least three taxa are required.

    Model strings initialize frequencies uniformly, transition ratios at 2,
    exchangeabilities equally, and gamma shape at 1. JC69 has no free
    substitution groups; K80 estimates kappa, F81 base_frequencies, HKY85
    and TN93 kappa plus base_frequencies, and GTR exchangeabilities plus
    base_frequencies. TN93's kappa group contains both transition ratios.
    Gamma alpha is estimated; category count and custom mixture rates/weights
    stay fixed. fixed_parameters names any of these applicable groups or 'all'.
    Fixing model groups does not disable branch-length optimization in ML stages.

    +G means four categories; +G4, +G8, etc. set their count explicitly.
    Model controls apply to likelihood stages only; analytical correction
    settings remain in distance_kwargs. Conflicting nested model controls raise.

    distance_method='likelihood' fits one shared model on a preliminary
    JC69/BIONJ tree before estimating pair distances. Complete deletion uses
    the same retained sites in both steps; pairwise deletion uses the alignment
    for the shared fit and comparable sites for each distance. Failures raise.
    branch_lengths='distance' fits nonnegative least-squares lengths; 'joining'
    retains raw estimates; 'likelihood' jointly refines lengths and model on the
    final topology, initialized from the preliminary model fit when present.
    fit_kwargs configures numerical likelihood fitting in both stages.

    nreplicates=0 skips bootstrapping. Positive values use column resampling with
    the same resolved distance settings. Selected support values annotate the primary
    tree without replacing its topology or lengths. The bootstrap consensus is a
    separate full-result field. Failed resamples raise by default; on_failure=
    'report' requires full=True, records failures, and conditions support on
    successful replicates. All failed means undefined support, not zero support.

    Return an independently owned ToyTree, or with full=True a dictionary with
    tree, joining_tree, distances (full distance result), diagnostics, fitting,
    settings, warnings, model_estimation (preliminary fit and observation
    policy), and bootstrap (None when disabled). Captured stage
    warnings are also emitted. seed controls bootstrap draws only.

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
    if method not in ("nj", "bionj"):
        raise ToytreeError("method must be 'nj' or 'bionj'.")
    if distance_method not in ("correction", "likelihood"):
        raise ToytreeError("distance_method must be 'correction' or 'likelihood'.")
    if branch_lengths not in ("distance", "joining", "likelihood"):
        raise ToytreeError(
            "branch_lengths must be 'distance', 'joining', or 'likelihood'."
        )
    if on_failure not in ("raise", "report") or (on_failure == "report" and not full):
        raise ToytreeError(
            "on_failure='report' requires full=True; otherwise use 'raise'."
        )
    validate_replicates(nreplicates, 0, "nreplicates must be a nonnegative integer.")
    for name, value in (
        ("distance_kwargs", distance_kwargs),
        ("fit_kwargs", fit_kwargs),
    ):
        if value is not None and not isinstance(value, Mapping):
            raise ToytreeError(f"{name} must be a mapping.")
    dkwargs = deepcopy(dict(distance_kwargs or {}))
    if {"full", "on_invalid", "alignment"} & dkwargs.keys():
        raise ToytreeError(
            "Workflow manages alignment, full, and on_invalid internally."
        )
    ml = distance_method == "likelihood" or branch_lengths == "likelihood"
    if ml:
        specification = resolve_model(model, rate_mixture, fixed_parameters)
    else:
        require_ml_controls(model, rate_mixture, fixed_parameters)
        specification = None
    if distance_method == "correction":
        dkwargs.setdefault("model", "JC69")
    else:
        reject_owned(dkwargs, "distance_kwargs")
    fkwargs = deepcopy(dict(fit_kwargs or {}))
    reject_owned(fkwargs, "fit_kwargs")
    if not ml and fit_kwargs is not None:
        raise ToytreeError("fit_kwargs requires a likelihood stage.")
    if set(fkwargs) - {
        "ambiguity",
        "max_length",
        "max_iter",
        "tol",
        "kappa_bounds",
        "min_frequency",
        "exchangeability_bounds",
        "alpha_bounds",
    }:
        raise ToytreeError("Unsupported fit_kwargs; see fit_sequence_tree parameters.")
    source = alignment if isinstance(alignment, Alignment) else Alignment(alignment)
    if source.nseqs < 3:
        raise ToytreeError("Sequence tree inference requires at least three taxa.")
    distance = (
        sequence_distance_matrix
        if distance_method == "correction"
        else sequence_distance_matrix_ml
    )
    defaults = {
        name: param.default
        for name, param in signature(distance).parameters.items()
        if name not in {"alignment", "full", "on_invalid"}
        and (distance_method == "correction" or name not in MODEL_KEYS)
    }
    unknown = set(dkwargs) - defaults.keys()
    if unknown:
        raise ToytreeError(f"Unknown distance options: {sorted(unknown)}.")
    defaults.update(dkwargs)
    dkwargs = defaults
    if ml:
        defaults = {
            name: param.default
            for name, param in signature(fit_sequence_tree).parameters.items()
            if name
            in {
                "ambiguity",
                "max_length",
                "max_iter",
                "tol",
                "kappa_bounds",
                "min_frequency",
                "exchangeability_bounds",
                "alpha_bounds",
            }
        }
        defaults.update(fkwargs)
        fkwargs = defaults
        if distance_method == "likelihood" and "ambiguity" not in (fit_kwargs or {}):
            fkwargs["ambiguity"] = dkwargs["ambiguity"]
    joining = matrix_to_bionj if method == "bionj" else matrix_to_nj
    captured = []
    seed_settings = deepcopy(seed)

    def stage(name, function, *args, **kwargs):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                return function(*args, **kwargs)
            finally:
                captured.extend(
                    {"stage": name, "message": str(w.message)} for w in caught
                )

    try:
        model_estimation = None
        if distance_method == "likelihood":
            distances, model_estimation = stage(
                "model_estimation",
                shared_ml_distances,
                source,
                specification,
                dkwargs,
                fkwargs,
            )
        else:
            distances = stage("distances", distance, source, full=True, **dkwargs)
        validated = ValidatedDistances(*validate_matrix(distances["distances"], 3))
        initial = stage("joining", joining, validated)
        tree, fitting = initial.copy(), None
        if branch_lengths != "joining":
            starting = stage(
                "distance_fit",
                fit_distance_tree,
                tree,
                validated,
                full=True,
            )
            tree, fitting = starting["tree"], {"distance": starting}
        if branch_lengths == "likelihood":
            fitted = stage(
                "likelihood_fit",
                fit_sequence_tree,
                tree,
                source,
                model=(
                    model_estimation["fit"]["fitted_model"]
                    if model_estimation
                    else specification.model
                ),
                rate_mixture=(
                    model_estimation["fit"]["rate_mixture"]
                    if model_estimation
                    else specification.rate_mixture
                ),
                fit_parameters=specification.fit_parameters,
                fit_alpha=specification.fit_alpha,
                full=True,
                **fkwargs,
            )
            tree = fitted["tree"]
            fitting["likelihood"] = fitted
        bootstrap = None
        if nreplicates:
            bootstrap = stage(
                "bootstrap",
                bootstrap_distance_tree,
                source,
                nreplicates=nreplicates,
                method=method,
                distance_method=distance_method,
                distance_kwargs=dkwargs,
                **(
                    dict(
                        model=model,
                        rate_mixture=rate_mixture,
                        fixed_parameters=fixed_parameters,
                        fit_kwargs=fit_kwargs,
                    )
                    if distance_method == "likelihood"
                    else {}
                ),
                seed=seed,
                support_method=support_method,
                on_failure=on_failure,
            )
            tree = map_split_support(tree, bootstrap["trees"], support_method)
        diagnostics = distance_tree_diagnostics(tree, validated)
    finally:
        for item in captured:
            warnings.warn(
                f"{item['stage']}: {item['message']}", UserWarning, stacklevel=2
            )
    if not full and json_path is None:
        return tree
    result = dict(
        tree=tree,
        joining_tree=initial,
        distances=distances,
        diagnostics=diagnostics,
        fitting=fitting,
        model_estimation=model_estimation,
        bootstrap=bootstrap,
        warnings=captured,
        settings=dict(
            method=method,
            distance_method=distance_method,
            distance_kwargs=dkwargs,
            branch_lengths=branch_lengths,
            model=deepcopy(model),
            estimation=deepcopy(specification.settings) if specification else None,
            fit_kwargs=fkwargs,
            nreplicates=int(nreplicates),
            seed=seed_settings,
            support_method=support_method,
            on_failure=on_failure,
        ),
    )

    write_result_json(json_path, result)
    return result if full else tree
