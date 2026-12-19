"""Resolve high-level estimation intent without changing low-level defaults."""

import re
from copy import deepcopy
from typing import NamedTuple

import numpy as np

from toytree.core.alignment import Alignment
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import SiteRateMixture
from toytree.utils import ToytreeError

GROUPS = {
    "JC69": (),
    "K80": ("kappa",),
    "F81": ("base_frequencies",),
    "HKY85": ("kappa", "base_frequencies"),
    "TN93": ("kappa", "base_frequencies"),
    "GTR": ("exchangeabilities", "base_frequencies"),
}
MODEL_KEYS = {
    "model",
    "base_frequencies",
    "kappa",
    "exchangeabilities",
    "rate_mixture",
    "fit_parameters",
    "fit_alpha",
    "fixed_parameters",
}


class ResolvedModel(NamedTuple):
    """Owned starting values and estimation intent, separate from fitted output."""

    model: NucleotideModel
    rate_mixture: SiteRateMixture | None
    fit_parameters: tuple
    fit_alpha: bool
    settings: dict


def resolve_model(model="JC69", rate_mixture=None, fixed_parameters=()):
    """Return independent starts, selected groups, and reproducible settings."""
    if isinstance(model, str):
        match = re.fullmatch(r"(JC69|K80|F81|HKY85|TN93|GTR)(?:\+G([0-9]*))?", model)
        if not match:
            raise ToytreeError(
                "model must be a supported DNA name, optionally +G or +G4, "
                "or a NucleotideModel."
            )
        name, categories = match.groups()
        if categories is not None:
            if rate_mixture is not None:
                raise ToytreeError("Specify gamma in model or rate_mixture, not both.")
            count = int(categories or 4)
            if count < 2:
                raise ToytreeError("Gamma estimation requires at least two categories.")
            rate_mixture = SiteRateMixture.discrete_gamma(1.0, count)
        kwargs = {}
        if name in ("F81", "HKY85", "TN93", "GTR"):
            kwargs["base_frequencies"] = [0.25] * 4
        if name == "GTR":
            kwargs["exchangeabilities"] = [1.0] * 6
        model = NucleotideModel(name, **kwargs)
    elif not isinstance(model, NucleotideModel):
        raise ToytreeError("model must be a supported name or NucleotideModel.")
    model = deepcopy(model)
    if rate_mixture is not None and not isinstance(rate_mixture, SiteRateMixture):
        raise ToytreeError("rate_mixture must be a SiteRateMixture.")
    mixture = deepcopy(rate_mixture)
    gamma = mixture is not None and mixture.alpha is not None
    allowed = GROUPS[model.name] + (("alpha",) if gamma else ())
    if isinstance(fixed_parameters, str):
        if fixed_parameters != "all":
            raise ToytreeError(
                "fixed_parameters must be a sequence of groups or 'all'."
            )
        fixed = allowed
    else:
        try:
            fixed = tuple(fixed_parameters)
        except TypeError as exc:
            raise ToytreeError(
                "fixed_parameters must be a sequence of groups or 'all'."
            ) from exc
        if any(not isinstance(x, str) for x in fixed) or len(set(fixed)) != len(fixed):
            raise ToytreeError("fixed_parameters requires unique parameter names.")
        if set(fixed) - set(allowed):
            raise ToytreeError(
                f"Unsupported fixed_parameters; allowed groups: {allowed}."
            )
    selected = tuple(x for x in GROUPS[model.name] if x not in fixed)
    fit_alpha = gamma and "alpha" not in fixed
    if fit_alpha and len(mixture.rates) < 2:
        raise ToytreeError("Gamma estimation requires at least two categories.")
    settings = dict(
        model=deepcopy(model),
        rate_mixture=mixture,
        fixed_parameters=tuple(x for x in allowed if x in fixed),
        fit_parameters=selected,
        fit_alpha=fit_alpha,
    )
    return ResolvedModel(model, mixture, selected, fit_alpha, settings)


def reject_owned(options, label):
    """Prevent conflicting ownership of model settings."""
    conflict = MODEL_KEYS.intersection(options)
    if conflict:
        raise ToytreeError(
            f"{label} contains managed model controls {sorted(conflict)}; "
            "use top-level model, rate_mixture, and fixed_parameters."
        )


def require_ml_controls(model, mixture, fixed):
    """Reject nondefault ML options on an analytical-only workflow."""
    try:
        empty_fixed = not isinstance(fixed, str) and len(fixed) == 0
    except TypeError:
        empty_fixed = False
    if (
        not isinstance(model, str)
        or model != "JC69"
        or mixture is not None
        or not empty_fixed
    ):
        raise ToytreeError(
            "model, rate_mixture, and fixed_parameters require a likelihood stage."
        )


def shared_ml_distances(source, specification, options, fit_options=None):
    """Fit a shared model on a preliminary tree, then estimate pair distances."""
    # Local imports keep the component layer independent of workflow imports.
    from toytree.infer.src.distance.bionj import matrix_to_bionj
    from toytree.infer.src.distance.distance_fit import fit_distance_tree
    from toytree.infer.src.distance.sequence_distance import sequence_distance_matrix
    from toytree.infer.src.distance.sequence_likelihood import (
        sequence_distance_matrix_ml,
    )
    from toytree.infer.src.likelihood.sequence_tree import fit_sequence_tree

    validate_ml_options(specification, options, fit_options)
    model = specification.model
    mixture = specification.rate_mixture
    selected = specification.fit_parameters
    fit_alpha = specification.fit_alpha
    settings = specification.settings
    options = deepcopy(options)
    ambiguity = options.get("ambiguity", "likelihood")
    deletion = options.get("deletion", "pairwise")
    if ambiguity not in ("likelihood", "missing") or deletion not in (
        "pairwise",
        "complete",
    ):
        raise ToytreeError("Invalid ML ambiguity or deletion policy.")
    if not isinstance(source, Alignment):
        source = Alignment(source)
    retained = np.ones(source.nsites, dtype=bool)
    if deletion == "complete":
        usable = "ACGTRYSWKMBDHV" if ambiguity == "likelihood" else "ACGT"
        retained = np.isin(source.to_numpy(), np.array(list(usable), dtype="S1")).all(
            axis=0
        )
        if not retained.any():
            raise ToytreeError(
                "Complete deletion leaves no comparable sites for model estimation."
            )
    fitting_source = source.select_sites(retained) if deletion == "complete" else source
    try:
        initial_distances = sequence_distance_matrix(
            fitting_source,
            model="JC69",
            deletion=deletion,
            ambiguity="fractional" if ambiguity == "likelihood" else "missing",
        )
        initial = matrix_to_bionj(initial_distances)
        initial = fit_distance_tree(initial, initial_distances)
        controls = deepcopy(fit_options or {})
        if "ambiguity" in controls and controls["ambiguity"] != ambiguity:
            raise ToytreeError(
                "fit_kwargs ambiguity must match distance_kwargs "
                "for shared model estimation."
            )
        controls["ambiguity"] = ambiguity
        fitted = fit_sequence_tree(
            initial,
            fitting_source,
            model=model,
            rate_mixture=mixture,
            fit_parameters=selected,
            fit_alpha=fit_alpha,
            full=True,
            **controls,
        )
    except (ToytreeError, FloatingPointError, np.linalg.LinAlgError) as exc:
        raise ToytreeError(
            f"Preliminary shared-model estimation failed: {exc}"
        ) from exc
    final_model, final_mixture = fitted["fitted_model"], fitted["rate_mixture"]
    parameters = dict(model=final_model.name, rate_mixture=final_mixture)
    if final_model.name in ("F81", "HKY85", "TN93", "GTR"):
        parameters["base_frequencies"] = final_model.base_frequencies
    rates = final_model.exchangeabilities
    if final_model.name in ("K80", "HKY85"):
        parameters["kappa"] = rates[1] / rates[0]
    elif final_model.name == "TN93":
        parameters["kappa"] = rates[[1, 4]] / rates[0]
    elif final_model.name == "GTR":
        parameters["exchangeabilities"] = rates
    distances = sequence_distance_matrix_ml(
        fitting_source, full=True, **parameters, **options
    )
    report = dict(
        fit=fitted,
        starting_tree=initial,
        settings=deepcopy(settings),
        deletion=deletion,
        ambiguity=ambiguity,
        retained_sites=np.flatnonzero(retained),
        n_sites=fitting_source.nsites,
    )
    return distances, report


def validate_ml_options(specification, distance_options, fit_options):
    """Validate shared-fit configuration before bootstrap draws are consumed."""
    from inspect import signature

    from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
    from toytree.infer.src.likelihood.sequence_tree import fit_sequence_tree

    distance_options = dict(distance_options)
    controls = dict(fit_options or {})
    allowed = {"deletion", "ambiguity", "max_distance"}
    if set(distance_options) - allowed:
        raise ToytreeError("Unknown or managed likelihood distance_kwargs option.")
    if distance_options.get("deletion", "pairwise") not in ("pairwise", "complete"):
        raise ToytreeError("deletion must be 'pairwise' or 'complete'.")
    ambiguity = distance_options.get("ambiguity", "likelihood")
    if ambiguity not in ("likelihood", "missing"):
        raise ToytreeError("ML ambiguity must be 'likelihood' or 'missing'.")
    maximum = distance_options.get("max_distance", 10.0)
    if (
        isinstance(maximum, (bool, np.bool_))
        or not isinstance(maximum, (int, float, np.integer, np.floating))
        or not np.isfinite(maximum)
        or not 1e-8 <= maximum <= 1e6
    ):
        raise ToytreeError("max_distance must be finite and between 1e-8 and 1e6.")
    reject_owned(controls, "fit_kwargs")
    defaults = {
        k: p.default
        for k, p in signature(fit_sequence_tree).parameters.items()
        if k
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
    if set(controls) - defaults.keys():
        raise ToytreeError("Unknown or managed fit_kwargs option.")
    if "ambiguity" in controls and controls["ambiguity"] != ambiguity:
        raise ToytreeError(
            "fit_kwargs ambiguity must match distance_kwargs "
            "for shared model estimation."
        )
    defaults.update(controls)
    for name in ("max_length", "tol"):
        value = defaults[name]
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, float, np.integer, np.floating))
            or not np.isfinite(value)
            or value <= 0
        ):
            raise ToytreeError(f"{name} must be finite and positive.")
    value = defaults["max_iter"]
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, np.integer))
        or value < 1
    ):
        raise ToytreeError("max_iter must be a positive integer.")
    model = specification.model
    mixture = specification.rate_mixture
    selected = specification.fit_parameters
    fit_alpha = specification.fit_alpha
    ModelCoordinates(
        model,
        selected,
        defaults["kappa_bounds"],
        defaults["min_frequency"],
        defaults["exchangeability_bounds"],
    )
    if fit_alpha:
        try:
            bounds = np.asarray(defaults["alpha_bounds"])
            valid = (
                bounds.shape == (2,)
                and bounds.dtype.kind in "iuf"
                and np.isfinite(bounds).all()
                and 0 < bounds[0] < bounds[1]
                and bounds[0] <= mixture.alpha <= bounds[1]
            )
        except (TypeError, ValueError):
            valid = False
        if not valid:
            raise ToytreeError("alpha_bounds must bracket the starting gamma shape.")
