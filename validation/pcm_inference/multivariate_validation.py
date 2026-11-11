"""Independent multivariate Gaussian generators and saved-fit recovery scoring."""

import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.special import exprel
from scipy.stats import chi2

from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance


def scenario_parameters(tree, units, scenario, replicate):
    """Specify dimensions/correlation before generation, independently of outcomes."""
    p = (
        max(2, tree.ntips // 4)
        if scenario == "BM_highdim"
        else 2 + (replicate // 4) % 2
    )
    rho = [0.7, 0.0][(replicate // 8) % 2]
    sd = np.linspace(0.6, 1.2, p)
    diffusion = (
        ((1 - rho) * np.eye(p) + rho * np.ones((p, p)))
        * sd[:, None]
        * sd[None, :]
        / units
    )
    model = "BM" if scenario.startswith("BM") else "OU"
    alpha = (
        np.zeros(p)
        if model == "BM"
        else np.full(p, 0.05 if scenario == "OU_weak" else 1.2) / units
    )
    if scenario == "OU_diagonal":
        alpha = np.linspace(0.3, 2.0, p) / units
    root = np.linspace(-0.3, 0.4, p)
    errors = np.zeros((tree.ntips, p, p))
    if scenario.endswith("error"):
        correlation = 1.25 * np.eye(p) - 0.25 * np.ones((p, p))
        noise_sd = np.linspace(0.15, 0.4, p)
        for index in range(tree.ntips):
            errors[index] = (
                correlation
                * noise_sd[:, None]
                * noise_sd[None, :]
                * (1 + index / tree.ntips)
            )
    return dict(
        p=p,
        rho=rho,
        diffusion=diffusion,
        alpha=alpha,
        root=root,
        error=errors,
        model=model,
    )


def independent_realization(tree, diffusion, alpha, root, error, rng):
    """Generate edge innovations and known-parameter oracle moments independently.

    The reference uses numerical exp-relative integrals and a full structural
    equation solve, or a separate edge-incidence Kronecker calculation for
    complete BM. No production covariance, fitting or simulation helper is used.
    """
    n, p = tree.ntips, len(root)
    values = np.empty((tree.nnodes, p))
    values[-1] = root
    innovation = [None] * (tree.nnodes - 1)
    transitions = [None] * (tree.nnodes - 1)
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        f = np.exp(-alpha * node.dist)
        q = (
            diffusion
            * node.dist
            * exprel(-(alpha[:, None] + alpha[None, :]) * node.dist)
        )
        transitions[node.idx], innovation[node.idx] = f, q
        values[node.idx] = (
            root
            + f * (values[node.up.idx] - root)
            + rng.multivariate_normal(np.zeros(p), q, check_valid="raise")
        )
    observed = values[:n].copy()
    for index, block in enumerate(error):
        if block.any():
            observed[index] += rng.multivariate_normal(
                np.zeros(p), block, check_valid="raise"
            )
    if not alpha.any() and not error.any():
        kernel = path_covariance(tree, all_nodes=True)
        cross = kernel[:, :n]
        means = root + cross @ np.linalg.solve(kernel[:n, :n], observed - root)
        scalar_variance = np.diag(kernel) - np.einsum(
            "ij,ji->i", cross, np.linalg.solve(kernel[:n, :n], cross.T)
        )
        covariances = np.maximum(scalar_variance, 0.0)[:, None, None] * diffusion
    else:
        equations = np.eye(tree.nnodes * p)
        for node in tree[:-1]:
            equations[
                node.idx * p : (node.idx + 1) * p,
                node.up.idx * p : (node.up.idx + 1) * p,
            ] = -np.diag(transitions[node.idx])
        transform = np.linalg.inv(equations)
        covariance = transform @ block_diag(*innovation, np.zeros((p, p))) @ transform.T
        observed_covariance = covariance[: n * p, : n * p] + block_diag(*error)
        cross = covariance[:, : n * p]
        means = (
            np.tile(root, tree.nnodes)
            + cross @ np.linalg.solve(observed_covariance, (observed - root).ravel())
        ).reshape(-1, p)
        conditional = covariance - cross @ np.linalg.solve(observed_covariance, cross.T)
        covariances = np.array(
            [
                conditional[i * p : (i + 1) * p, i * p : (i + 1) * p]
                for i in range(tree.nnodes)
            ]
        )
    means[-1], covariances[-1] = root, 0.0
    return values, observed, means, covariances


def multivariate_task(
    tree, units, scenario, rng, fit_seed, task, *, nstarts=10, max_iter=1000
):
    """Fit one predetermined scenario and save moments for refit-free scoring."""
    config = scenario_parameters(tree, units, scenario, task["replicate"])
    p, process = config["p"], config["model"]
    values, observed, oracle_mean, oracle_covariance = independent_realization(
        tree, config["diffusion"], config["alpha"], config["root"], config["error"], rng
    )
    names = [f"X{i+1}" for i in range(p)]
    data = pd.DataFrame(observed, index=tree.get_tip_labels(), columns=names)
    error = (
        {
            name: pd.DataFrame(block, index=names, columns=names)
            for name, block in zip(data.index, config["error"])
        }
        if config["error"].any()
        else None
    )
    selection = "diagonal" if scenario == "OU_diagonal" else "scalar"
    bounds = (0.0, 20.0 / units) if process == "OU" else (0.0, 20.0)
    fit = tree.pcm.fit_multivariate_continuous_ml(
        data.iloc[::-1],
        process,
        error_cov=error,
        selection=selection,
        bounds_alpha=bounds,
        nstarts=nstarts,
        max_iter=max_iter,
        seed=fit_seed,
    )
    reconstruction_error = None
    try:
        result = tree.pcm.infer_ancestral_states_multivariate_continuous_ml(
            data.iloc[::-1], error_cov=error, model_fit=fit
        )
    except Exception as exc:
        # Preserve a completed fit even if conditional reconstruction fails.
        result = None
        reconstruction_error = f"{type(exc).__name__}: {exc}"
    estimates, truth = {}, {}
    for i in range(p):
        estimates[f"root_{i}"] = fit.root_states.iloc[i]
        truth[f"root_{i}"] = config["root"][i]
        if process == "OU":
            estimates[f"alpha_{i}"] = fit.A.iloc[i, i] * units
            truth[f"alpha_{i}"] = config["alpha"][i] * units
        for j in range(i, p):
            estimates[f"R_{i}_{j}"] = fit.R.iloc[i, j] * units
            truth[f"R_{i}_{j}"] = config["diffusion"][i, j] * units
    estimated_r = fit.R.to_numpy() * units
    true_r = config["diffusion"] * units
    ancestry = [
        dict(
            node=node.idx,
            is_root=node.is_root(),
            truth=values[node.idx].tolist(),
            mean=result["data"]
            .loc[node.idx, [f"{name}_anc" for name in names]]
            .tolist(),
            covariance=result["node_covariance"][node.idx].to_numpy().tolist(),
            oracle_mean=oracle_mean[node.idx].tolist(),
            oracle_covariance=oracle_covariance[node.idx].tolist(),
        )
        for node in (tree[tree.ntips :] if result is not None else [])
    ]
    record = dict(
        estimates=estimates,
        truth=truth,
        converged=fit.converged,
        boundary=fit.boundary,
        message=fit.optimizer_message,
        optimizer_starts=fit.optimizer_starts.to_dict("records"),
        ntraits=p,
        correlation_truth=config["rho"],
        mean_design_rank=fit.mean_design_rank,
        diffusion_rank=fit.diffusion_rank,
        log_likelihood=fit.log_likelihood,
        nparams=fit.nparams,
        diffusion_relative_frobenius=float(
            np.linalg.norm(estimated_r - true_r) / np.linalg.norm(true_r)
        ),
        trait_names=names,
        observations=observed.tolist(),
        error_cov=config["error"].tolist(),
        root_truth=config["root"].tolist(),
        R_truth=config["diffusion"].tolist(),
        alpha_truth=config["alpha"].tolist(),
        R_estimate=fit.R.to_numpy().tolist(),
        alpha_estimate=np.diag(fit.A).tolist(),
        root_estimate=fit.root_states.tolist(),
        ancestral=ancestry,
        reconstruction_error=reconstruction_error,
    )
    if reconstruction_error is not None:
        record["error"] = (
            "Ancestral conditioning failed after fitting: " + reconstruction_error
        )
    return record


def moment_scores(truth, mean, covariance):
    """Score marginal intervals and the joint ellipsoid, including degenerate sets."""
    truth, mean, covariance = (
        np.asarray(truth),
        np.asarray(mean),
        np.asarray(covariance),
    )
    difference = truth - mean
    variance = np.maximum(np.diag(covariance), 0.0)
    marginal = np.abs(difference) <= 1.959963984540054 * np.sqrt(variance)
    # Standardize by marginal scales so measurement units do not alter rank.
    scale = np.sqrt(variance)
    scale[scale == 0] = 1.0
    standardized = covariance / scale[:, None] / scale[None, :]
    eigenvalues, eigenvectors = np.linalg.eigh((standardized + standardized.T) * 0.5)
    tolerance = 1e-10 * max(1.0, eigenvalues[-1])
    active = eigenvalues > tolerance
    coordinates = eigenvectors.T @ (difference / scale)
    rank = int(active.sum())
    in_support = bool(np.max(np.abs(coordinates[~active]), initial=0.0) <= 1e-10)
    mahalanobis = (
        float(np.sum(coordinates[active] ** 2 / eigenvalues[active])) if rank else 0.0
    )
    joint = in_support and (mahalanobis <= chi2.ppf(0.95, rank) if rank else True)
    return dict(
        squared_error=float(np.sum(difference**2)),
        ntraits=len(truth),
        marginal_covered=int(marginal.sum()),
        joint_covered=int(joint),
        joint_rank=rank,
        covariance_trace=float(variance.sum()),
    )


def _score_subset(records):
    """Keep node-weighted and equal-dataset summaries distinct and count failures."""
    out = dict(
        n_datasets=len(records),
        n_with_output=sum(bool(r.get("ancestral")) for r in records),
        n_converged=sum(bool(r.get("converged")) for r in records),
    )
    relative = [
        r["diffusion_relative_frobenius"]
        for r in records
        if r.get("diffusion_relative_frobenius") is not None
    ]
    out["diffusion_relative_frobenius_mean"] = (
        float(np.mean(relative)) if relative else None
    )
    out["diffusion_relative_frobenius_median"] = (
        float(np.median(relative)) if relative else None
    )
    for subset in ["nonroot", "root"]:
        section = {}
        for method in ["", "oracle_"]:
            per_dataset = []
            scores = []
            for record in records:
                rows = [
                    moment_scores(
                        node["truth"],
                        node[method + "mean"],
                        node[method + "covariance"],
                    )
                    for node in record.get("ancestral", [])
                    if node["is_root"] == (subset == "root")
                ]
                scores.extend(rows)
                if rows:
                    per_dataset.append(
                        dict(
                            marginal=sum(r["marginal_covered"] for r in rows)
                            / sum(r["ntraits"] for r in rows),
                            joint=np.mean([r["joint_covered"] for r in rows]),
                            mse=sum(r["squared_error"] for r in rows)
                            / sum(r["ntraits"] for r in rows),
                        )
                    )
            nscalar = sum(r["ntraits"] for r in scores)
            section["oracle" if method else "fitted"] = dict(
                n_nodes=len(scores),
                n_trait_values=nscalar,
                n_datasets=len(per_dataset),
                marginal_95_coverage=sum(r["marginal_covered"] for r in scores)
                / nscalar
                if nscalar
                else None,
                joint_95_coverage=float(np.mean([r["joint_covered"] for r in scores]))
                if scores
                else None,
                rmse=float(np.sqrt(sum(r["squared_error"] for r in scores) / nscalar))
                if nscalar
                else None,
                rank_deficient_nodes=sum(
                    r["joint_rank"] < r["ntraits"] for r in scores
                ),
                dataset_mean_marginal_95_coverage=float(
                    np.mean([r["marginal"] for r in per_dataset])
                )
                if per_dataset
                else None,
                dataset_mean_joint_95_coverage=float(
                    np.mean([r["joint"] for r in per_dataset])
                )
                if per_dataset
                else None,
            )
        out[subset] = section
    return out


def score_multivariate(records):
    """Summarize saved moments by shape, dimension and true diffusion correlation."""
    result = _score_subset(records)
    for label in ["shape", "ntraits", "correlation_truth"]:
        groups = sorted({r[label] for r in records if label in r})
        result["by_" + label] = {
            str(value): _score_subset([r for r in records if r.get(label) == value])
            for value in groups
        }
    return result
