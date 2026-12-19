"""Actual clade refits and joint held-out assay prediction for nonlinear PGLS."""

import copy
from dataclasses import dataclass

import numpy as np
import pandas as pd
from patsy import PatsyError, build_design_matrices, dmatrix

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.utils import ToytreeError

from .pgls_curve import curve_values
from .pgls_nonlinear_hierarchical import pgls_nonlinear_hierarchical

__all__ = ["cross_validate_pgls_nonlinear", "PCMNonlinearCVResult"]


def mask_fold(observations, responses, heldout):
    """Copy before masking EVERY held-out response, retaining predictors."""
    train = {a: f.copy(deep=True) for a, f in observations.items()}
    for frame in train.values():
        columns = [c for c in responses if c in frame]
        frame.loc[frame.species.isin(heldout), columns] = np.nan
    return train


def training_fixed_design(settings, tips, heldout):
    """Learn stateful nuisance-formula transforms using training species only."""
    settings = copy.deepcopy(settings)
    covariates = settings.get("covariates")
    if covariates is None:
        return settings, None
    train = [tip for tip in tips if tip not in heldout]
    formula = settings.get("formula", "~1")
    design = dmatrix(
        formula, covariates.loc[train], NA_action="raise", return_type="dataframe"
    )
    full = build_design_matrices(
        [design.design_info],
        covariates.loc[tips],
        NA_action="raise",
        return_type="dataframe",
    )[0]
    if "Intercept" not in full:
        raise ToytreeError("Fixed nuisance formula needs an intercept.")
    columns = [c for c in full if c != "Intercept"]
    names = [f"__cv_fixed_{j}" for j in range(len(columns))]
    settings["covariates"] = pd.DataFrame(
        full[columns].to_numpy(), index=tips, columns=names
    )
    settings["formula"] = "~" + (" + ".join(names) if names else "1")
    return settings, dict(formula=formula, columns=dict(zip(names, columns)))


def _predictive_components(fit, observations, heldout, error_cov):
    """Conditional assay means/covariances for aligned posterior draws."""
    data = fit._checkpoint["data"]
    draws = fit.draws
    pop = draws["population"]
    for assay, frame in observations.items():
        traits = list(data.assays[assay]["traits"])
        for _, row in frame[frame.species.isin(heldout)].iterrows():
            ys = [
                j
                for j, t in enumerate(traits)
                if t in data.responses and pd.notna(row[t])
            ]
            xs = [
                j
                for j, t in enumerate(traits)
                if t in data.predictors and pd.notna(row[t])
            ]
            if not ys:
                continue
            tip = data.tips.index(row.species)
            if error_cov is None:
                R = draws["within_cov:" + assay][:, :, tip]
            else:
                R = np.asarray(
                    error_cov[assay][row["sample"]].loc[traits, traits], float
                )
                R = np.broadcast_to(R, (*pop.shape[:2], *R.shape))
            names = [traits[j] for j in ys]
            yi = [data.traits.index(name) for name in names]
            mean = pop[:, :, tip, yi].copy()
            V = R[..., ys, :][..., ys]
            if xs:
                xi = [data.traits.index(traits[j]) for j in xs]
                Rxx = R[..., xs, :][..., xs]
                Ryx = R[..., ys, :][..., xs]
                gain = np.linalg.solve(Rxx, np.swapaxes(Ryx, -1, -2))
                mean += np.einsum(
                    "...ab,...a->...b",
                    gain,
                    row[[traits[j] for j in xs]].to_numpy(float) - pop[:, :, tip, xi],
                )
                V = V - Ryx @ gain
            yield (
                assay,
                row["sample"],
                row.species,
                names,
                row[names].to_numpy(float),
                mean,
                V,
            )


def joint_predictive_loglik(fit, observations, heldout, error_cov=None):
    """Joint held-out assay density, conditioning on same-specimen predictors.

    Each posterior draw preserves phylogenetic and response dependence. Sum the
    conditional log densities BEFORE integrating over draws; multiplying separate
    marginal predictive densities would incorrectly discard that dependence.
    """
    result = np.zeros(fit.draws["population"].shape[:2])
    ntotal = 0
    for assay, sample, species, names, value, mean, V in _predictive_components(
        fit, observations, heldout, error_cov
    ):
        L = np.linalg.cholesky(V)
        white = np.linalg.solve(L, (value - mean)[..., None])[..., 0]
        result -= 0.5 * (
            len(names) * np.log(2 * np.pi)
            + 2 * np.log(np.diagonal(L, axis1=-2, axis2=-1)).sum(-1)
            + np.sum(white**2, axis=-1)
        )
        ntotal += len(names)
    if ntotal == 0:
        raise ToytreeError("Fold has no observed response measurements to score.")
    return result, ntotal


def integrated_predictive_loglik(fit, observations, heldout, error_cov=None):
    """Integrate held-out Gaussian population responses within every draw.

    Condition on training population responses, latent predictors and parameters.
    A Gaussian integral combines the conditional phylogenetic process with all
    assay specimens jointly. This Rao--Blackwellization avoids importance-weight
    degeneracy caused merely by sampling unobserved response means. Remaining
    parameter/predictor integration still needs convergence and MCSE diagnostics.
    """
    data = fit._checkpoint["data"]
    draws = fit.draws
    pop = draws["population"]
    p, q = len(data.predictors), len(data.responses)
    f = data.design.shape[1]
    test = [i for i, tip in enumerate(data.tips) if tip in heldout]
    train = [i for i in range(len(data.tips)) if i not in test]
    if not test or not train:
        raise ToytreeError("Prediction needs held-out and training species.")
    pieces = list(_predictive_components(fit, observations, heldout, error_cov))
    ntotal = sum(len(item[3]) for item in pieces)
    if not ntotal:
        raise ToytreeError("Fold has no observed response measurements to score.")
    shape = fit.specification["shape"]
    result = np.empty(pop.shape[:2])
    for chain, draw in np.ndindex(result.shape):
        latent = pop[chain, draw]
        beta = draws["beta"][chain, draw]
        tau = draws.get("cutoff")
        widths = draws.get("width")
        g = curve_values(
            latent[:, 0],
            shape,
            None if tau is None else tau[chain, draw],
            None if widths is None else widths[chain, draw],
            q,
        )
        mean = data.design @ beta[:f] + g * beta[f]
        if p > 1:
            mean += latent[:, 1:p] @ beta[f + 1 :]
        lam = draws["lambda_"][chain, draw]
        C = data.kernel * lam
        np.fill_diagonal(C, np.diag(data.kernel))
        gain = np.linalg.solve(C[np.ix_(train, train)], C[np.ix_(train, test)]).T
        conditional = mean[test] + gain @ (latent[train, p:] - mean[train])
        kernel = C[np.ix_(test, test)] - gain @ C[np.ix_(train, test)]
        V = np.kron(kernel, draws["residual_cov"][chain, draw])
        L = np.linalg.cholesky(V)
        precision = np.zeros_like(V)
        h = np.zeros(len(V))
        constant = 0.0
        for _, _, species, names, value, assay_mean, R in pieces:
            tip = data.tips.index(species)
            yi = [data.responses.index(name) for name in names]
            indices = [test.index(tip) * q + j for j in yi]
            # Same-specimen predictor errors shift the conditional assay mean.
            shift = assay_mean[chain, draw] - latent[tip, p + np.asarray(yi)]
            residual = value - conditional[test.index(tip), yi] - shift
            r = R[chain, draw]
            lr = np.linalg.cholesky(r)
            inv = np.linalg.solve(lr.T, np.linalg.solve(lr, np.eye(len(r))))
            precision[np.ix_(indices, indices)] += inv
            h[indices] += inv @ residual
            constant -= 0.5 * (
                len(r) * np.log(2 * np.pi)
                + 2 * np.log(np.diag(lr)).sum()
                + residual @ inv @ residual
            )
        B = np.eye(len(V)) + L.T @ precision @ L
        lb = np.linalg.cholesky(B)
        white = np.linalg.solve(lb, L.T @ h)
        result[chain, draw] = constant - np.log(np.diag(lb)).sum() + 0.5 * white @ white
    return result, ntotal


def heldout_prediction_summary(fit, observations, heldout, error_cov=None, seed=None):
    """Marginal predictive intervals for display; scoring remains joint."""
    rng = np.random.default_rng(seed)
    rows = []
    for assay, sample, species, names, value, mean, V in _predictive_components(
        fit, observations, heldout, error_cov
    ):
        predictive = mean + np.einsum(
            "...ij,...j->...i", np.linalg.cholesky(V), rng.normal(size=mean.shape)
        )
        for j, name in enumerate(names):
            draws = predictive[..., j]
            rows.append(
                dict(
                    assay=assay,
                    sample=sample,
                    species=species,
                    trait=name,
                    observed=value[j],
                    mean=float(mean[..., j].mean()),
                    lower=float(np.quantile(draws, 0.025)),
                    upper=float(np.quantile(draws, 0.975)),
                )
            )
    return pd.DataFrame(rows)


def score_log_draws(loglik):
    """Log predictive mean, autocorrelation-aware batch MCSE and weight ESS.

    Weight ESS diagnoses integration concentration; it is not MCMC ESS.
    The log-scale MCSE is a delta-method estimate from within-chain batches.
    """
    maximum = loglik.max()
    weights = np.exp(loglik - maximum)
    mean = weights.mean()
    score = maximum + np.log(mean)
    batches = []
    for chain in weights:
        size = max(10, int(np.sqrt(len(chain))))
        count = len(chain) // size
        if count >= 2:
            batches.extend(chain[: count * size].reshape(count, size).mean(axis=1))
    mcse = (
        np.std(batches, ddof=1) / np.sqrt(len(batches)) / mean
        if len(batches) >= 4
        else np.nan
    )
    ess = weights.sum() ** 2 / np.sum(weights**2)
    return dict(
        log_predictive_density=float(score),
        mcse=float(mcse),
        integration_weight_ess=float(ess),
    )


@dataclass
class PCMNonlinearCVResult:
    """Fold scores and pairwise differences, with every fit and failure retained."""

    scores: pd.DataFrame
    differences: pd.DataFrame
    predictions: pd.DataFrame
    fits: dict
    failures: pd.DataFrame
    specification: dict


@add_subpackage_method(PhyloCompAPI)
def cross_validate_pgls_nonlinear(
    tree,
    responses,
    predictor,
    observations,
    *,
    assay_spec,
    models,
    folds,
    seed=None,
    standardization=None,
    error_cov=None,
    **fit_settings,
):
    """Refit prespecified hierarchical models after withholding clade responses.

    ``models`` maps labels to shape/cutoff/bound/prior settings. ``folds`` is a
    species-indexed Series or mapping covering all tips. Predictor observations
    in held-out species are retained. Each fold must be monophyletic. Identity
    scaling is the default; ``standardization='training'`` computes scaling from
    training species only. Explicit scaling must be independently prespecified.

    Joint held-out assay densities integrate over latent states and parameters.
    Scores can be unreliable when importance weights concentrate; inspect MCSE,
    integration_weight_ess and convergence. No pointwise LOO approximation or
    posterior model probabilities are calculated. Changes in held-out responses
    cannot affect training, scaling, or random streams. Expensive fits can pass
    checkpoint_path via individual model specifications (distinct paths per fold
    are generated). All attempted fits, including failures, are returned.
    """
    if isinstance(responses, str):
        responses = [responses]
    assignment = pd.Series(folds)
    tips = tree.get_tip_labels()
    if (
        not assignment.index.is_unique
        or set(assignment.index) != set(tips)
        or assignment.isna().any()
    ):
        raise ToytreeError("folds must assign every species exactly once.")
    if not isinstance(models, dict) or len(models) < 2:
        raise ToytreeError("Provide at least two prespecified models.")
    if len(set(assignment)) < 2:
        raise ToytreeError("At least two folds are required.")
    for label in pd.unique(assignment):
        species = assignment.index[assignment == label].tolist()
        clade = tree.get_mrca_node(*species)
        if set(clade.get_leaf_names()) != set(species):
            raise ToytreeError(f"Fold {label} is not a clade.")
    streams = np.random.SeedSequence(seed).spawn(len(set(assignment)) * len(models))
    rows = []
    fits = {}
    failures = []
    predictions = []
    counter = 0
    for fold in pd.unique(assignment):
        heldout = assignment.index[assignment == fold].tolist()
        train = mask_fold(observations, responses, heldout)
        scaling = standardization
        if isinstance(standardization, str):
            if standardization != "training":
                raise ToytreeError("Unknown standardization setting.")
            scaling = {}
            for assay, spec in assay_spec.items():
                frame = train[assay].loc[~train[assay].species.isin(heldout)]
                for trait in spec["traits"]:
                    scaling[trait] = (
                        float(frame[trait].mean()),
                        float(frame[trait].std()),
                    )
        for name, spec in models.items():
            kwargs = {**copy.deepcopy(fit_settings), **copy.deepcopy(spec)}
            stream = streams[counter]
            counter += 1
            kwargs.pop("seed", None)
            if "checkpoint_path" in kwargs:
                kwargs["checkpoint_path"] = (
                    str(kwargs["checkpoint_path"]) + f".fold-{counter}"
                )
            row = dict(
                fold=fold,
                model=name,
                success=False,
                converged=False,
                log_predictive_density=np.nan,
                mcse=np.nan,
                integration_weight_ess=np.nan,
            )
            try:
                kwargs, fixed_design = training_fixed_design(kwargs, tips, heldout)
                fit = pgls_nonlinear_hierarchical(
                    tree,
                    responses,
                    predictor,
                    train,
                    assay_spec=assay_spec,
                    error_cov=error_cov,
                    standardization=scaling,
                    seed=int(stream.generate_state(1)[0]),
                    **kwargs,
                )
                if fixed_design is not None:
                    fit.specification["training_fixed_design"] = fixed_design
                fits[(fold, name)] = fit
                if not fit.complete:
                    raise ToytreeError("Incomplete posterior fit; score withheld.")
                values, n = integrated_predictive_loglik(
                    fit, observations, heldout, error_cov
                )
                display = heldout_prediction_summary(
                    fit,
                    observations,
                    heldout,
                    error_cov,
                    int(stream.generate_state(2)[1]),
                )
                predictions.append(display.assign(fold=fold, model=name))
                row.update(
                    score_log_draws(values),
                    success=True,
                    converged=fit.converged,
                    measurements=n,
                    training_fingerprint=fit._checkpoint["data"].fingerprint,
                )
            except (
                ValueError,
                RuntimeError,
                PatsyError,
                np.linalg.LinAlgError,
                ToytreeError,
            ) as exc:
                failures.append(dict(fold=fold, model=name, error=str(exc)))
            rows.append(row)
    scores = pd.DataFrame(rows)
    differences = []
    names = list(models)
    for fold in pd.unique(assignment):
        frame = scores[scores.fold == fold].set_index("model")
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                left, right = frame.loc[a], frame.loc[b]
                differences.append(
                    dict(
                        fold=fold,
                        model_a=a,
                        model_b=b,
                        difference=left.log_predictive_density
                        - right.log_predictive_density,
                        mcse=np.hypot(left.mcse, right.mcse),
                        resolved_computation=bool(
                            left.success
                            and right.success
                            and left.converged
                            and right.converged
                            and np.isfinite(left.mcse + right.mcse)
                            and left.integration_weight_ess >= 400
                            and right.integration_weight_ess >= 400
                        ),
                    )
                )
    return PCMNonlinearCVResult(
        scores,
        pd.DataFrame(differences),
        pd.concat(predictions, ignore_index=True) if predictions else pd.DataFrame(),
        fits,
        pd.DataFrame(failures),
        dict(
            models=copy.deepcopy(models),
            folds=assignment.copy(),
            question="Predict response assays in another clade "
            "given its measured predictors",
            preprocessing="training folds"
            if isinstance(standardization, str)
            else "prespecified",
            note="Scores and MCSEs are Bayesian predictive quantities, "
            "not bootstrap p-values.",
        ),
    )
