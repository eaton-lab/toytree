"""Independent generators and reusable scoring for character-model studies."""

import numpy as np
import pandas as pd


def hidden_task(tree, units, scenario, rng, fit_seed):
    """Generate event histories independently of the fitter's Q and expm code."""
    rates = {
        "homogeneous": (0.4, 0.4),
        "weak": (0.3, 0.6),
        "strong": (0.08, 1.6),
        "misspecified": (0.08, 1.6),
    }[scenario]
    # Observed-major ordering. Construct the generator explicitly, not through
    # production constraints, and simulate exponential waiting-time events.
    q = (
        np.array(
            [
                [0, 0.15, rates[0], 0],
                [0.15, 0, 0, rates[1]],
                [rates[0], 0, 0, 0.15],
                [0, rates[1], 0.15, 0],
            ]
        )
        / units
    )
    if scenario == "misspecified":
        q[2, 0], q[3, 1] = 0.4 / units, 0.3 / units
    np.fill_diagonal(q, -q.sum(axis=1))
    states = np.empty(tree.nnodes, dtype=int)
    states[-1] = rng.integers(4)
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        state, elapsed = states[node.up.idx], 0.0
        while True:
            rate = -q[state, state]
            if rate == 0:
                break
            elapsed += rng.exponential(1 / rate)
            if elapsed >= node.dist:
                break
            probs = q[state].copy()
            probs[state] = 0
            state = rng.choice(4, p=probs / rate)
        states[node.idx] = state
    data = pd.Series(states[: tree.ntips] // 2, name="x")
    fitted = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        data, 2, state_labels=[0, 1], nstarts=10, seed=fit_seed
    )
    homogeneous = tree.pcm.infer_ancestral_states_discrete_ctmc(
        data, 2, model="ER", state_labels=[0, 1], root_prior=[0.5, 0.5]
    )
    fit = fitted["model_fit"]
    component_rates = fit.simulation_params["observed_rates"][:, 0, 1] * units
    # Only recovery scoring sorts exchangeable rates. No fitted output is
    # relabeled using truth, and misspecified rates get no artificial target.
    estimates = {
        "slow_observed_rate": float(min(component_rates)),
        "fast_observed_rate": float(max(component_rates)),
        "switching_rate": float(fit.simulation_params["hidden_rates"][0, 1] * units),
    }
    truth = (
        {}
        if scenario == "misspecified"
        else {
            "slow_observed_rate": min(rates),
            "fast_observed_rate": max(rates),
            "switching_rate": 0.15,
        }
    )
    finite = fit.optimizer_starts.log_likelihood.to_numpy()
    finite = finite[np.isfinite(finite)]
    estimates["start_loglik_range"] = float(np.ptp(finite)) if finite.size else np.nan
    # The same observed dataset is reconstructed under both candidate models.
    ancestral = []
    distances = np.zeros(tree.nnodes)
    for node in tree.traverse("preorder"):
        if not node.is_root():
            distances[node.idx] = distances[node.up.idx] + node.dist
    height = max(distances[: tree.ntips])
    for node in tree[tree.ntips :]:
        ancestral.append(
            dict(
                node=node.idx,
                depth=distances[node.idx] / height,
                true_state=int(states[node.idx] // 2),
                true_hidden=int(states[node.idx] % 2),
                hidden_model=list(fitted["data"].loc[node.idx, "x_anc_posterior"]),
                homogeneous_model=list(
                    homogeneous["data"].loc[node.idx, "x_anc_posterior"]
                ),
            )
        )
    return dict(
        estimates=estimates,
        truth=truth,
        converged=fit.converged,
        boundary=fit.boundary,
        message=fit.optimizer_message,
        optimizer_starts=fit.optimizer_starts.to_dict("records"),
        log_likelihood=fit.log_likelihood,
        nparams=fit.nparams,
        homogeneous_log_likelihood=homogeneous["model_fit"].log_likelihood,
        homogeneous_converged=homogeneous["model_fit"].converged,
        ancestral=ancestral,
    )


def score_ancestral_probabilities(group):
    """Score saved probabilities, retaining zero-mass errors and denominators."""
    output = {}
    for model in ["hidden_model", "homogeneous_model"]:
        summary = {}
        for depth in ["all", "deep", "recent"]:
            rows = [
                node
                for record in group
                for node in record.get("ancestral", [])
                if depth == "all"
                or (depth == "deep" and node["depth"] <= 0.5)
                or (depth == "recent" and node["depth"] > 0.5)
            ]
            if not rows:
                summary[depth] = {"n_nodes": 0}
                continue
            p = np.array([node[model] for node in rows])
            truth = np.array([node["true_state"] for node in rows])
            assigned = p[np.arange(len(rows)), truth]
            bad = assigned <= 0
            bins = []
            for lower, upper in zip(np.arange(5) / 5, np.arange(1, 6) / 5):
                mask = (p[:, 1] >= lower) & (
                    (p[:, 1] < upper) if upper < 1 else (p[:, 1] <= upper)
                )
                bins.append(
                    dict(
                        lower=lower,
                        upper=upper,
                        n=int(mask.sum()),
                        mean_probability=float(p[mask, 1].mean())
                        if mask.any()
                        else None,
                        observed_frequency=float(truth[mask].mean())
                        if mask.any()
                        else None,
                    )
                )
            summary[depth] = dict(
                n_nodes=len(rows),
                misclassification=float(np.mean(p.argmax(axis=1) != truth)),
                brier_score=float(np.mean(np.sum((p - np.eye(2)[truth]) ** 2, axis=1))),
                log_loss=float(-np.log(assigned).mean()) if not bad.any() else None,
                zero_probability_errors=int(bad.sum()),
                calibration=bins,
            )
        output[model] = summary
    output["datasets_with_ancestral_output"] = sum(
        bool(r.get("ancestral")) for r in group
    )
    return output


def regime_task(tree, units, scenario, rng, fit_seed):
    """Generate independent affine transitions and compare fitted/oracle intervals."""
    process = "BM" if scenario == "BM" else "OU"
    regime = pd.Series(["B" if n.idx % 3 == 0 else "A" for n in tree])
    regime.iloc[-1] = "A"
    if scenario == "OU_rare":
        regime[:] = "A"
        regime.iloc[0] = "B"
    rates = (
        dict(A=0.15 / units, B=1.2 / units)
        if process == "BM"
        else dict(A=0.5 / units, B=0.5 / units)
    )
    alpha = 0.0 if process == "BM" else (0.15 if scenario == "OU_rare" else 1.2) / units
    optima, root = dict(A=-0.4, B=0.9), -0.4
    error = (
        np.linspace(0.1, 0.3, tree.ntips)
        if scenario == "OU_error"
        else np.zeros(tree.ntips)
    )
    values = np.zeros(tree.nnodes)
    values[-1] = root
    equations, forcing, innovation = (
        np.eye(tree.nnodes),
        np.zeros(tree.nnodes),
        np.zeros(tree.nnodes),
    )
    forcing[-1] = root
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        label, t = regime[node.idx], node.dist
        a = np.exp(-alpha * t)
        v = rates[label] * (
            t if alpha == 0 else -np.expm1(-2 * alpha * t) / (2 * alpha)
        )
        shift = (1 - a) * optima[label]
        values[node.idx] = a * values[node.up.idx] + shift + rng.normal(0, np.sqrt(v))
        # An independent dense equation solve supplies the oracle comparator.
        equations[node.idx, node.up.idx] = -a
        forcing[node.idx], innovation[node.idx] = shift, v
    observed = values[: tree.ntips] + rng.normal(0, error)
    y = pd.Series(observed, name="x")
    rec = tree.pcm.infer_ancestral_states_continuous_regime_ml(
        y.iloc[::-1],
        regime.iloc[::-1],
        process,
        y_stderr=pd.Series(error),
        bounds_alpha=(0.0, 20.0 / units),
        nstarts=10,
        seed=fit_seed,
    )
    fit = rec["model_fit"]
    transform = np.linalg.inv(equations)
    mean = transform @ forcing
    covariance = transform @ np.diag(innovation) @ transform.T
    C = covariance[: tree.ntips, : tree.ntips] + np.diag(error**2)
    oracle_mean = mean + covariance[:, : tree.ntips] @ np.linalg.solve(
        C, observed - mean[: tree.ntips]
    )
    oracle_var = np.diag(
        covariance
        - covariance[:, : tree.ntips] @ np.linalg.solve(C, covariance[: tree.ntips])
    )
    ancestral = [
        dict(
            node=n.idx,
            is_root=n.is_root(),
            truth=values[n.idx],
            mean=rec["data"].loc[n.idx, "x_anc"],
            variance=rec["data"].loc[n.idx, "x_anc_var"],
            oracle_mean=oracle_mean[n.idx],
            oracle_variance=max(0.0, oracle_var[n.idx]),
        )
        for n in tree[tree.ntips :]
    ]
    estimates = {"root": fit.root_state}
    truth = {"root": root}
    for label in ["A", "B"]:
        estimates[f"sigma2_{label}"] = fit.parameter_table.loc[label, "sigma2"] * units
        truth[f"sigma2_{label}"] = rates[label] * units
        if process == "OU":
            estimates[f"optimum_{label}"] = fit.parameter_table.loc[label, "optimum"]
            truth[f"optimum_{label}"] = optima[label]
    if process == "OU":
        estimates["alpha"] = fit.parameter_table.alpha.iloc[0] * units
        truth["alpha"] = alpha * units
    return dict(
        estimates=estimates,
        truth=truth,
        converged=fit.converged,
        boundary=fit.boundary,
        message=fit.optimizer_message,
        optimizer_starts=fit.optimizer_starts.to_dict("records"),
        mean_design_condition=fit.mean_design_condition,
        log_likelihood=fit.log_likelihood,
        nparams=fit.nparams,
        ancestral=ancestral,
    )


def score_ancestral_intervals(group):
    """Score stored Gaussian predictions; separate root and nonroot uncertainty."""
    output = {
        "datasets_with_ancestral_output": sum(bool(r.get("ancestral")) for r in group)
    }
    for subset in ["nonroot", "root"]:
        nodes = [
            n
            for r in group
            for n in r.get("ancestral", [])
            if n["is_root"] == (subset == "root")
        ]
        section = {"n_nodes": len(nodes)}
        for method in ["", "oracle_"]:
            if not nodes:
                continue
            errors = np.array([n[method + "mean"] - n["truth"] for n in nodes])
            variance = np.array([n[method + "variance"] for n in nodes])
            section[method + "prediction"] = dict(
                rmse=float(np.sqrt(np.mean(errors**2))),
                bias=float(np.mean(errors)),
                mean_variance=float(np.mean(variance)),
            )
            if subset != "root":
                section[method + "prediction"]["conditional_95_coverage"] = float(
                    np.mean(abs(errors) <= 1.96 * np.sqrt(variance))
                )
        output[subset] = section
    return output
