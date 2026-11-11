"""Column bootstrap of sequence-distance trees with explicit replicate accounting."""

import warnings
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.core.alignment import Alignment
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.bionj import matrix_to_bionj
from toytree.infer.src.distance.neighbor_joining import matrix_to_nj
from toytree.infer.src.distance.sequence_distance import (
    _alignment,
    sequence_distance_matrix,
)
from toytree.infer.src.distance.sequence_likelihood import sequence_distance_matrix_ml
from toytree.infer.src.trees._split_support import validate_support_method
from toytree.infer.src.workflows._workflow_model import (
    reject_owned,
    require_ml_controls,
    resolve_model,
    shared_ml_distances,
    validate_ml_options,
)
from toytree.utils import ToytreeError

from ._bootstrap import bootstrap_consensus, bootstrap_rng, validate_replicates

__all__ = ["bootstrap_distance_tree"]


def bootstrap_distance_tree(
    alignment,
    *,
    nreplicates=100,
    method="bionj",
    distance_method="correction",
    distance_kwargs=None,
    model="JC69",
    rate_mixture=None,
    fixed_parameters=(),
    fit_kwargs=None,
    seed=None,
    support_method="fbp",
    min_freq=0.5,
    on_failure="raise",
):
    """Resample alignment columns and summarize NJ/BIONJ unrooted splits.

    Parameters
    ----------
    alignment : Alignment, mapping, array, or DataFrame
        Aligned DNA observations. Parse files explicitly with read_alignment.
    nreplicates : int, default=100
        Number of alignment-column resamples. Must be positive.
    method : {"nj", "bionj"}, default="bionj"
        Joining method used for distance-inferred topologies.
    distance_method : {"correction", "likelihood"}, default="correction"
        Use analytical distances, or estimate a shared model on a preliminary
        tree before calculating pairwise likelihood distances.
    distance_kwargs : mapping or None, default=None
        Distance-estimator options. Analytical corrections accept their model
        name here; ML model controls belong in the top-level arguments.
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
        Numerical controls for the preliminary shared-model likelihood fit.
        Model specification and parameter selection belong at top level.
    seed : int, numpy.random.Generator, or None, default=None
        Random source for ordered column draws. A supplied generator advances.
        Failed or excluded draws are never replaced.
    support_method : {"fbp", "tbe", "fbp,tbe"}, default="fbp"
        Exact split frequency, transfer bootstrap expectation, or both. Combined
        mode stores fbp and tbe as edge features and keeps FBP in support.
        Only accepted replicates contribute; consensus selection uses exact
        frequencies regardless of the selected support label.
    min_freq : float, default=0.5
        Inclusive exact-frequency threshold for consensus topology selection.
    on_failure : {"raise", "report"}, default="raise"
        Raise on failed replicates, or retain records and warn about exclusions.
        Support is undefined when no replicates are accepted.

    Returns
    -------
    dict
        Accepted replicate trees, consensus, per-draw records and support accounting.

    Notes
    -----
    Resample the original number of columns with replacement, using the same
    indices for every taxon. This assumes exchangeable sites; it is not a block,
    locus, or parametric bootstrap. At least three taxa and one site are required.
    A seed gives reproducible draws; a supplied NumPy Generator is advanced.

    Default support is Felsenstein bootstrap proportion (FBP): the fraction of accepted
    replicate trees containing exactly the same unrooted split, counted at most
    once per replicate. Root placement and branch lengths do not affect matches.
    Values are proportions in [0, 1], not percentages. Excluded replicates do not
    enter the denominator; no accepted replicates means undefined support.
    TBE gives partial credit to near-matching splits. Tips and the root have no
    inferred split support. The returned support_method identifies the measure.

    distance_method='correction' uses sequence_distance_matrix; 'likelihood'
    uses a shared-model fit followed by sequence_distance_matrix_ml.
    distance_kwargs forwards deletion and ambiguity; analytical corrections
    also accept their model settings there. full/on_invalid are managed internally and
    cannot be supplied. Empirical frequencies, when requested, are reestimated
    in each replicate.
    For likelihood distances, top-level model (name with optional +G suffix or
    NucleotideModel), rate_mixture and fixed_parameters control estimation.
    Each replicate refits a shared model on its own preliminary JC69/BIONJ tree;
    parameters are estimated by default, or fixed by named group / 'all'.
    fit_kwargs configures that fit. model_estimations retains per-draw fit
    reports (None on failure), and estimation_settings records resolved intent.
    Analytical correction behavior is unchanged.

    method is 'nj' or 'bionj'. Signed inferred lengths are retained in replicate
    trees; their counts are reported with one summary warning. Consensus uses
    topology-only copies (unit lengths) so negative estimates neither disappear
    nor selectively remove replicates. Its lengths are unit drawing lengths,
    not averaged substitution lengths. Tips/root have no inferred split support.
    min_freq follows consensus_tree (inclusive threshold, default .5).

    Always return a dictionary: consensus (ToyTree or None), trees (successful
    replicate ToyTrees), replicates (one row per requested draw), n_requested,
    n_successful, n_failed, support_denominator, support_conditional_on_success,
    method, distance_method, min_freq. Replicate rows record zero-based replicate
    index, success, error, negative_edges and captured warnings.

    on_failure='raise' raises after collecting failures. 'report' returns all
    records and warns once. Support then uses successful replicates only and is
    explicitly conditional on success: failed replicates are not evidence against
    a split. If all fail, consensus is None. No replacement draws are generated.
    Bootstrap support measures resampling stability, not a posterior probability
    or protection against alignment/model errors. Failed/negative results should
    be inspected before interpretation.
    """
    support_method = validate_support_method(support_method)
    validate_replicates(nreplicates, 1, "nreplicates must be a positive integer.")
    if method not in ("nj", "bionj"):
        raise ToytreeError("method must be 'nj' or 'bionj'.")
    if distance_method not in ("correction", "likelihood"):
        raise ToytreeError("distance_method must be 'correction' or 'likelihood'.")
    if on_failure not in ("raise", "report"):
        raise ToytreeError("on_failure must be 'raise' or 'report'.")
    if (
        isinstance(min_freq, (bool, np.bool_))
        or not isinstance(min_freq, (int, float, np.integer, np.floating))
        or not np.isfinite(min_freq)
        or not 0 <= min_freq <= 1
    ):
        raise ToytreeError("min_freq must lie in [0, 1].")
    if distance_kwargs is not None and not isinstance(distance_kwargs, Mapping):
        raise ToytreeError("distance_kwargs must be a mapping.")
    kwargs = dict(distance_kwargs or {})
    if fit_kwargs is not None and not isinstance(fit_kwargs, Mapping):
        raise ToytreeError("fit_kwargs must be a mapping.")
    reject_owned(fit_kwargs or {}, "fit_kwargs")
    if distance_method == "likelihood":
        reject_owned(kwargs, "distance_kwargs")
        specification = resolve_model(model, rate_mixture, fixed_parameters)
    else:
        require_ml_controls(model, rate_mixture, fixed_parameters)
        if fit_kwargs is not None:
            raise ToytreeError("fit_kwargs requires likelihood distances.")
        specification = None
    if {"full", "on_invalid"} & kwargs.keys():
        raise ToytreeError("Bootstrap manages full and on_invalid internally.")
    distance = (
        sequence_distance_matrix
        if distance_method == "correction"
        else sequence_distance_matrix_ml
    )
    joining = matrix_to_bionj if method == "bionj" else matrix_to_nj
    source = alignment if isinstance(alignment, Alignment) else Alignment(alignment)
    if source.nseqs < 3:
        raise ToytreeError("Bootstrap NJ/BIONJ requires at least three taxa.")
    # Validate options before starting; reuse immutable data across draws.
    if specification is None:
        with warnings.catch_warnings(record=True):
            distance(source, on_invalid="nan", **kwargs)
    else:
        validate_ml_options(specification, kwargs, fit_kwargs)
    rng = bootstrap_rng(seed)
    prepared = PreparedAlignment(*_alignment(source, "fractional"))
    policy = (
        "fractional"
        if kwargs.get(
            "ambiguity", "missing" if distance_method == "correction" else "likelihood"
        )
        in ("fractional", "likelihood")
        else "missing"
    )
    prepared.encoded(policy)
    prepared.complete_mask(policy)
    trees, rows, model_estimations = [], [], []
    for replicate in range(nreplicates):
        columns = rng.integers(0, source.nsites, size=source.nsites)
        tree, estimation, error, negative, caught = _distance_replicate(
            source,
            prepared,
            columns,
            specification,
            kwargs,
            fit_kwargs,
            distance,
            joining,
        )
        if tree is not None:
            trees.append(tree)
        model_estimations.append(estimation)
        rows.append((replicate, not bool(error), error, negative, caught))
    nfailed = nreplicates - len(trees)
    if nfailed and on_failure == "raise":
        first = next(row for row in rows if not row[1])
        raise ToytreeError(
            f"{nfailed}/{nreplicates} bootstrap replicates failed; "
            f"first replicate {first[0]}: {first[2]}. "
            "Use on_failure='report' to inspect all replicate records."
        )
    consensus = bootstrap_consensus(
        trees, min_freq, support_method, strip_distances=True
    )
    negative_replicates = sum(row[3] > 0 for row in rows)
    if nfailed or negative_replicates:
        warnings.warn(
            f"Bootstrap: {len(trees)}/{nreplicates} successful replicates; "
            f"{nfailed} failed, {negative_replicates} with negative edges. "
            "Split support uses successful replicates; inspect replicates.",
            UserWarning,
            stacklevel=2,
        )
    return dict(
        consensus=consensus,
        trees=trees,
        replicates=pd.DataFrame(
            rows,
            columns=["replicate", "success", "error", "negative_edges", "warnings"],
        ),
        n_requested=int(nreplicates),
        n_successful=len(trees),
        n_failed=nfailed,
        support_method=support_method,
        support_denominator=len(trees),
        support_conditional_on_success=bool(nfailed),
        model_estimations=model_estimations,
        estimation_settings=specification.settings if specification else None,
        method=method,
        distance_method=distance_method,
        min_freq=float(min_freq),
    )


def _distance_replicate(
    source, prepared, columns, specification, kwargs, fit_kwargs, distance, joining
):
    """Execute one preselected draw with local fit state and captured warnings."""
    sampled = prepared.select_sites(columns)
    tree = None
    error, negative = "", 0
    estimation = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if specification is None:
                matrix = distance(sampled, **kwargs)
            else:
                distances, estimation = shared_ml_distances(
                    source.select_sites(columns),
                    specification,
                    kwargs,
                    fit_kwargs,
                )
                matrix = distances["distances"]
            tree = joining(matrix, negative_edges="allow")
        except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
            error = str(exc)
        else:
            negative = sum(n.dist < 0 for n in tree[:-1])
    return tree, estimation, error, negative, tuple(str(w.message) for w in caught)
