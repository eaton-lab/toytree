"""Information-criterion comparisons of reversible models on one topology."""

import warnings
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import (
    _SequencePruning,
    fit_sequence_tree,
)
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import SiteRateMixture
from toytree.utils import ToytreeError

__all__ = ["compare_sequence_models"]

_SELECTIONS = {
    "JC69": (),
    "K80": ("kappa",),
    "F81": ("base_frequencies",),
    "HKY85": ("kappa", "base_frequencies"),
    "TN93": ("kappa", "base_frequencies"),
    "GTR": ("exchangeabilities", "base_frequencies"),
}
_DEFAULTS = dict(
    max_length=10.0,
    kappa_bounds=(1e-3, 1e3),
    min_frequency=1e-6,
    exchangeability_bounds=(1e-3, 1e3),
    alpha_bounds=(0.05, 100.0),
    max_iter=500,
    tol=1e-6,
)


def _criteria(score, nparameters, nsites):
    """Use independent sites as observations; AICc needs n > k + 1."""
    aic = -2 * score + 2 * nparameters
    return dict(
        AIC=aic,
        AICc=aic + 2 * nparameters * (nparameters + 1) / (nsites - nparameters - 1)
        if nsites > nparameters + 1
        else np.nan,
        BIC=-2 * score + nparameters * np.log(nsites),
    )


def _specifications(models, ncategories, alpha, options):
    """Validate every candidate and shared control before fitting any model."""
    if isinstance(models, (str, bytes, Mapping, set, frozenset)):
        raise ToytreeError("models must be a nonempty sequence of model names.")
    try:
        names = tuple(models)
    except TypeError as exc:
        raise ToytreeError(
            "models must be a nonempty sequence of model names."
        ) from exc
    if not names or any(not isinstance(n, str) for n in names):
        raise ToytreeError("models must contain supported model names.")
    names = tuple(n.upper() for n in names)
    if len(set(names)) != len(names):
        raise ToytreeError("models requires unique names (ignoring case).")
    if any(n.removesuffix("+G") not in _SELECTIONS for n in names):
        raise ToytreeError(
            "Supported models are JC69, K80, F81, HKY85, TN93, GTR, optionally +G."
        )
    if (
        isinstance(ncategories, (bool, np.bool_))
        or not isinstance(ncategories, (int, np.integer))
        or ncategories < 2
    ):
        raise ToytreeError("ncategories must be an integer of at least two.")
    # Validate gamma controls even if no +G candidate was requested.
    mixture = SiteRateMixture.discrete_gamma(alpha, ncategories)
    try:
        bounds = np.asarray(options["alpha_bounds"])
        if bounds.shape != (2,) or bounds.dtype.kind not in "iuf":
            raise ValueError
        lo, hi = bounds.astype(float)
        if not np.isfinite(bounds).all() or not 0 < lo < hi or not lo <= alpha <= hi:
            raise ValueError
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "alpha_bounds must be positive increasing finite bounds containing alpha."
        ) from exc
    for end in (lo, hi):
        SiteRateMixture.discrete_gamma(end, ncategories)
    for key in ("max_length", "tol"):
        value = options[key]
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, float, np.integer, np.floating))
            or not np.isfinite(value)
            or value <= 0
        ):
            raise ToytreeError(f"{key} must be a finite positive number.")
    value = options["max_iter"]
    if (
        isinstance(value, (bool, np.bool_))
        or not isinstance(value, (int, np.integer))
        or value < 1
    ):
        raise ToytreeError("max_iter must be a positive integer.")
    specs = []
    for name in names:
        family = name.removesuffix("+G")
        kwargs = {} if family in ("JC69", "K80") else dict(base_frequencies=[0.25] * 4)
        if family == "GTR":
            kwargs["exchangeabilities"] = [1.0] * 6
        model = NucleotideModel(family, **kwargs)
        coords = ModelCoordinates(
            model,
            _SELECTIONS[family],
            options["kappa_bounds"],
            options["min_frequency"],
            options["exchangeability_bounds"],
        )
        specs.append(
            (name, model, mixture if name.endswith("+G") else None, len(coords.starts))
        )
    return specs


def compare_sequence_models(
    tree,
    alignment,
    models=("JC69", "K80", "F81", "HKY85", "TN93", "GTR"),
    *,
    ambiguity="likelihood",
    ncategories=4,
    alpha=1.0,
    criterion="BIC",
    fit_kwargs=None,
    on_error="raise",
    full=False,
):
    """Compare fitted nucleotide models on the same topology and observations.

    models is a nonempty sequence of unique case-insensitive family names:
    JC69, K80, F81, HKY85, TN93, GTR. Add '+G' to estimate discrete-gamma
    shape with a fixed ncategories (default four). Both homogeneous and +G
    candidates may be supplied. All free parameters of each family and branch
    lengths are estimated. Starts use equal frequencies, transition ratios two,
    and GTR exchangeabilities one. alpha defaults to one for +G starts. Each
    candidate starts independently from the same tree; input order cannot
    determine starting values. The existing fitter also tries its neutral start.

    ambiguity matches fit_sequence_tree and is common to every fit. Wholly unknown
    columns under this policy are excluded from fitting and the IC sample size;
    other columns count once, even when missing observations occur at some tips.
    Repeated patterns count as their original sites, not as one observation.
    n_sites_input and n_sites (nonempty columns) are reported. The likelihood
    is unchanged by this omission; full fits restore zero-valued site scores
    at the original unknown-column positions. Empty padding therefore cannot
    relax the fitter's per-site convergence tolerance.

    The parameter count k includes one length per distinct observable unrooted
    edge split, plus model dimensions 0/1/3/4/5/8 respectively, plus one for +G.
    The four estimated frequencies contribute three degrees of freedom. GT is
    the fixed GTR reference. Root stems/unobservable edges contribute none;
    binary drawing-root halves and serial unary edges count their sum once.
    Zero/boundary estimates retain the model's nominal dimension. Category
    rates and weights induced by gamma shape are not separately estimated.

    AIC=-2*logL+2*k; BIC=-2*logL+k*log(n_sites); AICc adds
    2*k*(k+1)/(n_sites-k-1) to AIC and is NaN when n_sites <= k+1.
    These are conventional site-based approximations, not confidence estimates
    or evidence of model adequacy. Correlated sites, boundary estimates, weak
    identification, topology misspecification and local optima limit their
    interpretation. No topology search, model averaging or significance tests
    are performed. criterion ('AIC', 'AICc', or default 'BIC') selects which
    column defines best_model and rank. All three scores/deltas are returned.

    fit_kwargs accepts shared max_length, max_iter, tol, kappa_bounds,
    exchangeability_bounds, min_frequency, and alpha_bounds controls from
    fit_sequence_tree; other keys raise. Tree/model/observation choices cannot
    vary between fits through this mapping. Invalid specifications and shared
    inputs raise before fitting. on_error='raise' stops on a fit failure;
    'record' retains failed rows with NaN scores and the error. All failed fits
    still raise. Fit warnings are retained per row and summarized once. Valid
    boundary/flat fits remain ranked with flags; failures never enter rankings.

    Return a DataFrame in supplied candidate order, indexed by canonical model
    name, with counts, likelihood/ICs/deltas/rank, success, error, warnings,
    at_bound, locally_flat, and aicc_defined (the sample-size condition, not fit
    success). Its attrs record criterion and
    completeness. With full=True return comparison, fits (ordered tuple with
    None for failures), best_model, best_fit, criterion, complete, ambiguity,
    n_sites, n_sites_input and ncategories. Exact criterion ties choose the
    lexically first model name, independent of input order. If every successful
    AICc is undefined and criterion='AICc', best_model/best_fit are None.
    Inputs stay unchanged; returned fits contain independently owned trees.
    """
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    if not isinstance(criterion, str) or criterion not in ("AIC", "AICc", "BIC"):
        raise ToytreeError("criterion must be 'AIC', 'AICc', or 'BIC'.")
    if not isinstance(on_error, str) or on_error not in ("raise", "record"):
        raise ToytreeError("on_error must be 'raise' or 'record'.")
    if fit_kwargs is not None and not isinstance(fit_kwargs, Mapping):
        raise ToytreeError("fit_kwargs must be a mapping or None.")
    options = dict(_DEFAULTS)
    supplied = {} if fit_kwargs is None else dict(fit_kwargs)
    if set(supplied) - set(options):
        raise ToytreeError(
            "Unsupported fit_kwargs; only shared numerical "
            "fitting controls are accepted."
        )
    options.update(supplied)
    specs = _specifications(models, ncategories, alpha, options)
    if not isinstance(ambiguity, str) or ambiguity not in ("likelihood", "missing"):
        raise ToytreeError("ambiguity must be 'likelihood' or 'missing'.")
    codes, labels = _alignment(alignment, "fractional", minimum=2)
    prepared = PreparedAlignment(codes, labels)
    context = _SequencePruning(tree, prepared, NucleotideModel(), ambiguity)
    if (
        tree.ntips < 2
        or (context.tip_observed == 0).any()
        or not (context.n_observed >= 2).any()
    ):
        raise ToytreeError(
            "Fitting requires observations at every tip and jointly observed sites."
        )
    nonempty = context.n_observed > 0
    nsites = int(nonempty.sum())
    ninput = context.nsites
    if nsites != ninput:
        prepared = prepared.select_sites(nonempty)
    groups, _ = edge_groups(tree, tree.get_tip_labels())
    if any(
        sum(tree[i].dist for i in indices) > options["max_length"]
        for _, indices in groups
    ):
        raise ToytreeError("Initial split sums exceed max_length.")
    del context
    rows, fits = [], []
    for name, model, mixture, nmodel in specs:
        fitted, error = None, ""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                fitted = fit_sequence_tree(
                    tree,
                    prepared,
                    model=model,
                    ambiguity=ambiguity,
                    rate_mixture=mixture,
                    fit_parameters=_SELECTIONS[model.name],
                    fit_alpha=mixture is not None,
                    full=True,
                    **options,
                )
                if nsites != ninput:
                    sites = np.zeros(ninput)
                    sites[nonempty] = fitted["site_log_likelihoods"].to_numpy()
                    fitted["site_log_likelihoods"] = pd.Series(
                        sites, name="log_likelihood"
                    )
            except ToytreeError as exc:
                if on_error == "raise":
                    raise ToytreeError(
                        f"Model comparison failed for {name}: {exc}"
                    ) from exc
                error = str(exc)
        ngamma = int(mixture is not None)
        k = len(groups) + nmodel + ngamma
        score = np.nan if fitted is None else fitted["log_likelihood"]
        rows.append(
            dict(
                model=name,
                n_sites_input=ninput,
                n_sites=nsites,
                n_branch_parameters=len(groups),
                n_model_parameters=nmodel,
                n_rate_parameters=ngamma,
                n_parameters=k,
                log_likelihood=score,
                **_criteria(score, k, nsites),
                aicc_defined=bool(nsites > k + 1),
                success=fitted is not None,
                error=error,
                warnings=tuple(str(w.message) for w in caught),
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
        fits.append(fitted if full else None)
    table = pd.DataFrame(rows).set_index("model")
    table[["at_bound", "locally_flat"]] = table[["at_bound", "locally_flat"]].astype(
        "boolean"
    )
    if not table.success.any():
        raise ToytreeError(
            "All model comparison fits failed: " + "; ".join(table.error.unique())
        )
    for key in ("AIC", "AICc", "BIC"):
        table[f"delta_{key}"] = table[key] - table[key].min()
    table["rank"] = table[criterion].rank(method="min").astype("Int64")
    complete = bool(table.success.all())
    eligible = [name for name in table.index if np.isfinite(table.at[name, criterion])]
    best = (
        min(eligible, key=lambda name: (table.at[name, criterion], name))
        if eligible
        else None
    )
    table.attrs.update(
        criterion=criterion, complete=complete, best_model=best, ambiguity=ambiguity
    )
    notices = []
    if not complete:
        notices.append(
            f"{int((~table.success).sum())} failed fits; comparison incomplete"
        )
    if any(table.warnings):
        notices.append("fit warnings retained in the comparison table")
    if table.at_bound.any() or table.locally_flat.any():
        notices.append("boundary or locally flat fits require caution")
    if not table.aicc_defined.all():
        notices.append("AICc undefined where n_sites <= n_parameters + 1")
    if notices:
        warnings.warn(
            "Model comparison: " + "; ".join(notices) + ".", UserWarning, stacklevel=2
        )
    result = dict(
        comparison=table,
        fits=tuple(fits),
        best_model=best,
        best_fit=None if best is None else fits[table.index.get_loc(best)],
        criterion=criterion,
        complete=complete,
        ambiguity=ambiguity,
        n_sites=nsites,
        n_sites_input=ninput,
        ncategories=int(ncategories),
    )
    return result if full else table
