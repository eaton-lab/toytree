"""Composable sequence-to-tree workflow with explicit stage diagnostics."""

import warnings
from collections.abc import Mapping
from copy import deepcopy
from inspect import signature

import numpy as np

from toytree.core.alignment import Alignment
from toytree.utils import ToytreeError

from ._split_support import map_split_support
from .bionj import bionj_tree
from .distance_diagnostics import distance_tree_diagnostics
from .distance_fit import fit_distance_tree
from .neighbor_joining import neighbor_joining_tree
from .nucleotide_model import NucleotideModel
from .sequence_bootstrap import bootstrap_sequence_tree
from .sequence_distance import sequence_distance_matrix
from .sequence_likelihood import sequence_distance_matrix_ml
from .sequence_tree import fit_sequence_tree

__all__ = ["infer_sequence_tree"]


def infer_sequence_tree(
    alignment,
    *,
    method="bionj",
    distance_method="correction",
    distance_kwargs=None,
    branch_lengths="distance",
    sequence_model=None,
    fit_kwargs=None,
    nreplicates=0,
    seed=None,
    on_failure="raise",
    full=False,
):
    """Infer an unrooted NJ/BIONJ tree, optionally refining lengths and support.

    Defaults to JC69 corrected distances, BIONJ, and nonnegative least squares.
    Existing alignment inputs and Alignment objects are accepted. Read files
    explicitly with read_alignment. At least three taxa are required.

    distance_kwargs forwards distance-model options; full/on_invalid are managed
    here. branch_lengths='distance' fits nonnegative lengths; 'joining' retains
    signed joining estimates; 'likelihood' first fits nonnegative starting lengths,
    then optimizes lengths under the required explicit NucleotideModel. Only the
    latter accepts fit_kwargs (ambiguity, max_length, max_iter, tol). Model
    parameters and topology are never optimized by this workflow.

    nreplicates=0 skips bootstrapping. Positive values use column resampling with
    the same resolved distance settings. Split frequencies annotate the primary
    tree without replacing its topology or lengths. The bootstrap consensus is a
    separate full-result field. Failed resamples raise by default; on_failure=
    'report' requires full=True, records failures, and conditions support on
    successful replicates. All failed means undefined support, not zero support.

    Return an independently owned ToyTree, or with full=True a dictionary with
    tree, joining_tree, distances (full distance result), diagnostics, fitting,
    settings, warnings, and bootstrap (None when disabled). Captured stage
    warnings are also emitted. seed controls bootstrap draws only.
    """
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
    if (
        isinstance(nreplicates, (bool, np.bool_))
        or not isinstance(nreplicates, (int, np.integer))
        or nreplicates < 0
    ):
        raise ToytreeError("nreplicates must be a nonnegative integer.")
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
    dkwargs.setdefault("model", "JC69")
    fkwargs = deepcopy(dict(fit_kwargs or {}))
    if branch_lengths != "likelihood" and (
        sequence_model is not None or fit_kwargs is not None
    ):
        raise ToytreeError(
            "sequence_model and fit_kwargs require branch_lengths='likelihood'."
        )
    if branch_lengths == "likelihood" and not isinstance(
        sequence_model, NucleotideModel
    ):
        raise ToytreeError(
            "Likelihood refinement requires an explicit NucleotideModel."
        )
    if set(fkwargs) - {"ambiguity", "max_length", "max_iter", "tol"}:
        raise ToytreeError(
            "fit_kwargs accepts only ambiguity, max_length, max_iter, and tol."
        )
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
    }
    unknown = set(dkwargs) - defaults.keys()
    if unknown:
        raise ToytreeError(f"Unknown distance options: {sorted(unknown)}.")
    defaults.update(dkwargs)
    dkwargs = defaults
    if branch_lengths == "likelihood":
        defaults = {
            name: param.default
            for name, param in signature(fit_sequence_tree).parameters.items()
            if name in {"ambiguity", "max_length", "max_iter", "tol"}
        }
        defaults.update(fkwargs)
        fkwargs = defaults
    joining = bionj_tree if method == "bionj" else neighbor_joining_tree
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
        distances = stage("distances", distance, source, full=True, **dkwargs)
        initial = stage("joining", joining, distances["distances"])
        tree, fitting = initial.copy(), None
        if branch_lengths != "joining":
            starting = stage(
                "distance_fit",
                fit_distance_tree,
                tree,
                distances["distances"],
                full=True,
            )
            tree, fitting = starting["tree"], {"distance": starting}
        if branch_lengths == "likelihood":
            fitted = stage(
                "likelihood_fit",
                fit_sequence_tree,
                tree,
                source,
                model=sequence_model,
                full=True,
                **fkwargs,
            )
            tree = fitted["tree"]
            fitting["likelihood"] = fitted
        bootstrap = None
        if nreplicates:
            bootstrap = stage(
                "bootstrap",
                bootstrap_sequence_tree,
                source,
                nreplicates=nreplicates,
                method=method,
                distance_method=distance_method,
                distance_kwargs=dkwargs,
                seed=seed,
                on_failure=on_failure,
            )
            tree = map_split_support(tree, bootstrap["trees"])
        diagnostics = distance_tree_diagnostics(tree, distances["distances"])
    finally:
        for item in captured:
            warnings.warn(
                f"{item['stage']}: {item['message']}", UserWarning, stacklevel=2
            )
    if not full:
        return tree
    return dict(
        tree=tree,
        joining_tree=initial,
        distances=distances,
        diagnostics=diagnostics,
        fitting=fitting,
        bootstrap=bootstrap,
        warnings=captured,
        settings=dict(
            method=method,
            distance_method=distance_method,
            distance_kwargs=dkwargs,
            branch_lengths=branch_lengths,
            sequence_model=deepcopy(sequence_model),
            fit_kwargs=fkwargs,
            nreplicates=int(nreplicates),
            seed=seed_settings,
            on_failure=on_failure,
        ),
    )
