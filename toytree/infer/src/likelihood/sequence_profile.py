"""Fixed-topology gamma-shape profiles with explicit optimization failures."""

import warnings

import numpy as np
import pandas as pd

from toytree.infer.src.likelihood.sequence_tree import fit_sequence_tree
from toytree.infer.src.models.site_rates import SiteRateMixture
from toytree.utils import ToytreeError

__all__ = ["profile_sequence_tree_alpha"]


def profile_sequence_tree_alpha(
    tree,
    alignment,
    alphas,
    *,
    model=None,
    ambiguity="likelihood",
    ncategories=4,
    fit_parameters=(),
    max_length=10.0,
    kappa_bounds=(1e-3, 1e3),
    min_frequency=1e-6,
    exchangeability_bounds=(1e-3, 1e3),
    max_iter=500,
    tol=1e-6,
    on_error="raise",
    full=False,
):
    """Refit nuisance parameters at each supplied gamma shape on a fixed tree.

    alphas is a nonempty vector of unique finite positive shapes. Rows retain
    supplied order, including for unsorted grids. ncategories is fixed and must
    be at least two. Each fit starts from the same supplied tree and model;
    there is no order-dependent warm start. Branch lengths and explicitly
    selected substitution fit_parameters are reestimated at every alpha using the
    independently verified fit_sequence_tree solver. This is a profile over
    the selected nuisance parameters, not a slice holding fitted lengths fixed.
    All remaining model parameters, topology and category count remain fixed.

    Return a DataFrame indexed by alpha with log_likelihood, delta_log_likelihood
    (best successful grid score minus this score), success, error, warnings,
    at_bound and locally_flat. Boundary flags concern fitted nuisance parameters
    and edge lengths; alpha is fixed within each row. Zero fitted lengths count
    as boundaries. These are numerical diagnostics, not confidence estimates.

    on_error="raise" stops on a failed fit. "record" retains failed rows with
    NaN scores and one summary warning; all failed fits still raise. Invalid
    alpha grids and category counts always raise before fitting. Numerical and
    input errors reported by fitting are recorded only when explicitly requested.
    Failed rows cannot become optima; missing rows leave the profile incomplete.
    Fit warnings are retained per row and summarized once, not silently discarded.

    full=True returns profile, fits (tuple in grid order, None for failures),
    best_fit, best_alpha, complete, flat_profile, best_at_grid_boundary,
    ncategories, fit_parameters and ambiguity. A flat_profile requires at least
    two successful fits whose log likelihoods span at most 1e-6; this numerical
    flag does not quantify statistical precision. A boundary maximum means a
    best grid value is at the lowest or highest supplied alpha (ties within
    1e-6 included). Widen/refine the grid when appropriate; no interpolation or
    automatic confidence threshold is applied. The best fit is only the best
    verified grid fit, not a certified continuous or global optimum. Tree copies
    preserve the same root/stem conventions as fit_sequence_tree.
    """
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    if not isinstance(on_error, str) or on_error not in ("raise", "record"):
        raise ToytreeError("on_error must be 'raise' or 'record'.")
    try:
        raw = np.asarray(alphas)
        if raw.ndim != 1 or not raw.size or raw.dtype.kind not in "iuf":
            raise ValueError
        grid = np.array(raw, dtype=float, copy=True)
        if (
            not np.isfinite(grid).all()
            or (grid <= 0).any()
            or len(np.unique(grid)) != len(grid)
        ):
            raise ValueError
    except (TypeError, ValueError, OverflowError) as exc:
        raise ToytreeError(
            "alphas requires unique finite positive real values."
        ) from exc
    mixtures = [SiteRateMixture.discrete_gamma(a, ncategories) for a in grid]
    if ncategories < 2:
        raise ToytreeError("Gamma profiling requires at least two categories.")
    # Freeze iterable parameter selections so a generator is not consumed once
    # for the first grid point and silently omitted from subsequent fits.
    if isinstance(fit_parameters, str):
        raise ToytreeError("fit_parameters must be a sequence of parameter names.")
    try:
        selected = tuple(fit_parameters)
    except TypeError as exc:
        raise ToytreeError("fit_parameters must be a sequence.") from exc

    fits, rows = [], []
    for alpha, mixture in zip(grid, mixtures):
        fitted = None
        error = ""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                fitted = fit_sequence_tree(
                    tree,
                    alignment,
                    model=model,
                    ambiguity=ambiguity,
                    rate_mixture=mixture,
                    fit_parameters=selected,
                    max_length=max_length,
                    kappa_bounds=kappa_bounds,
                    min_frequency=min_frequency,
                    exchangeability_bounds=exchangeability_bounds,
                    max_iter=max_iter,
                    tol=tol,
                    full=True,
                )
            except ToytreeError as exc:
                if on_error == "raise":
                    raise ToytreeError(
                        f"Gamma profile failed at alpha={alpha}: {exc}"
                    ) from exc
                error = str(exc)
        fits.append(fitted if full else None)
        rows.append(
            dict(
                alpha=alpha,
                log_likelihood=np.nan if fitted is None else fitted["log_likelihood"],
                success=fitted is not None,
                error=error,
                warnings=tuple(str(item.message) for item in caught),
                at_bound=pd.NA
                if fitted is None
                else bool(
                    fitted["parameters"].at_bound.any()
                    or fitted["edges"].upper_bound.any()
                    or fitted["edges"].zero_bound.any()
                ),
                locally_flat=pd.NA
                if fitted is None
                else bool(
                    fitted["parameters"].locally_flat.any()
                    or fitted["edges"].locally_flat.any()
                ),
            )
        )
    table = pd.DataFrame(rows).set_index("alpha")
    table[["at_bound", "locally_flat"]] = table[["at_bound", "locally_flat"]].astype(
        "boolean"
    )
    success = table.success.to_numpy()
    if not success.any():
        raise ToytreeError(
            "All gamma profile fits failed: " + "; ".join(table.error.unique())
        )
    maximum = float(table.log_likelihood.max())
    table.insert(1, "delta_log_likelihood", maximum - table.log_likelihood)
    winners = table.index[success & (table.delta_log_likelihood.to_numpy() <= 1e-6)]
    # Choose the numerically highest likelihood; a true tie picks the smallest
    # alpha, independently of caller grid order.
    best = min(
        np.flatnonzero(success), key=lambda i: (-rows[i]["log_likelihood"], grid[i])
    )
    complete = bool(success.all())
    flat = bool(
        success.sum() >= 2
        and table.log_likelihood.max() - table.log_likelihood.min() <= 1e-6
    )
    boundary = bool(grid.min() in winners or grid.max() in winners)
    notices = []
    if not complete:
        notices.append(f"{int((~success).sum())} failed fits (profile incomplete)")
    if any(table.warnings):
        notices.append("fit warnings retained in the profile table")
    if flat:
        notices.append("numerically flat over successful grid points")
    if boundary:
        notices.append("best grid likelihood reaches a grid boundary")
    if notices:
        warnings.warn(
            "Gamma profile: " + "; ".join(notices) + ".", UserWarning, stacklevel=2
        )
    result = dict(
        profile=table,
        fits=tuple(fits),
        best_fit=fits[best],
        best_alpha=float(grid[best]),
        complete=complete,
        flat_profile=flat,
        best_at_grid_boundary=boundary,
        ncategories=int(ncategories),
        fit_parameters=selected,
        ambiguity=ambiguity,
    )
    return result if full else table
