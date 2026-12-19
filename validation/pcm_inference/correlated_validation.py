"""Independent paired-CTMC histories, recovery and checkpointed bootstrap studies."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def event_history(tree, q, prior, rng):
    """Generate exponential waiting-time events independently of pruning and expm."""
    states = np.empty(tree.nnodes, dtype=int)
    states[-1] = rng.choice(4, p=prior)
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        current, time = states[node.up.idx], 0.0
        while -q[current, current] > 0:
            rate = -q[current, current]
            time += rng.exponential(1 / rate)
            if time >= node.dist:
                break
            p = q[current].copy()
            p[current] = 0.0
            current = rng.choice(4, p=p / rate)
        states[node.idx] = current
    return states


def independent_endpoints(tree, q, prior, rng):
    """Sample the independent bootstrap null using exact binary transition formulas.

    This avoids an event-by-event loop at saturated fitted rates. Recovery
    datasets still use Gillespie histories; no production simulator or pruning
    kernel is called by either generator.
    """
    states = np.empty(tree.nnodes, dtype=int)
    states[-1] = rng.choice(4, p=prior)
    rates = [(q[0, 2], q[2, 0]), (q[0, 1], q[1, 0])]
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        parent = states[node.up.idx]
        child = []
        for value, (forward, reverse) in zip([parent // 2, parent % 2], rates):
            total = forward + reverse
            change = -np.expm1(-total * node.dist) if total else 0.0
            p_one = (
                (1.0 - reverse / total * change if value else forward / total * change)
                if total
                else float(value)
            )
            child.append(int(rng.random() < p_one))
        states[node.idx] = 2 * child[0] + child[1]
    return states


def fit_pair(tree, data, prior, seed):
    """Use identical three-start controls, retrying failures or nonnested optima."""
    seeds = seed.spawn(2)
    fits, attempts = {}, []
    for nstarts in [3, 10]:
        for model, stream in zip(["independent", "dependent"], seeds):
            fitted = tree.pcm.fit_discrete_correlated_ctmc(
                data,
                model,
                state_labels={"X1": [0, 1], "X2": [0, 1]},
                root_prior=prior,
                nstarts=nstarts,
                seed=stream,
            )
            fits[model] = fitted
            attempts.append(
                dict(
                    model=model,
                    nstarts=nstarts,
                    log_likelihood=fitted.log_likelihood,
                    converged=fitted.converged,
                    message=fitted.optimizer_message,
                    optimizer_starts=fitted.optimizer_starts.to_dict("records"),
                )
            )
        difference = (
            fits["dependent"].log_likelihood - fits["independent"].log_likelihood
        )
        if all(f.converged for f in fits.values()) and difference >= -1e-7:
            break
    valid = (
        all(f.converged and np.isfinite(f.log_likelihood) for f in fits.values())
        and difference >= -1e-7
    )
    statistic = max(0.0, 2 * difference) if valid else None
    return fits, attempts, statistic


def bootstrap_comparison(tree, data, fits, observed, prior, seed, task, nsims):
    """Checkpoint each bootstrap pair and retain worst/best p bounds for failures."""
    from validation.pcm_inference.run_validation import write_json

    cache = Path(task["path"]).with_suffix("")
    cache.mkdir(parents=True, exist_ok=True)
    missing = data.isna().to_numpy()
    q = fits["independent"].qmatrix
    fingerprint = hashlib.sha256(
        q.tobytes() + prior.tobytes() + missing.tobytes()
    ).hexdigest()
    draws = []
    for index, stream in enumerate(seed.spawn(nsims)):
        path = cache / f"bootstrap-{index:03d}.json"
        if path.exists():
            draw = json.loads(path.read_text())
            if draw["null_fingerprint"] != fingerprint:
                raise RuntimeError(
                    "Cached bootstrap null parameters or evidence changed."
                )
        else:
            data_seed, fit_seed = stream.spawn(2)
            states = independent_endpoints(
                tree, q, prior, np.random.default_rng(data_seed)
            )
            simulated = pd.DataFrame(
                {"X1": states[: tree.ntips] // 2, "X2": states[: tree.ntips] % 2}
            )
            simulated = simulated.mask(missing)
            try:
                _, attempts, statistic = fit_pair(tree, simulated, prior, fit_seed)
                draw = dict(index=index, statistic=statistic, attempts=attempts)
            except Exception as exc:
                draw = dict(
                    index=index, statistic=None, error=f"{type(exc).__name__}: {exc}"
                )
            draw["null_fingerprint"] = fingerprint
            write_json(path, draw)
        draws.append(draw)
    failures = sum(d["statistic"] is None for d in draws)
    exceedances = sum(
        d["statistic"] is not None and d["statistic"] >= observed for d in draws
    )
    lower, upper = (
        (1 + exceedances) / (nsims + 1),
        (1 + exceedances + failures) / (nsims + 1),
    )
    return dict(
        nsims=nsims,
        failed=failures,
        exceedances=exceedances,
        pvalue=lower if failures == 0 else None,
        pvalue_bounds=[lower, upper],
        observed_statistic=observed,
        bounds_meaning="Worst/best failed-draw assignment; not a confidence interval.",
        failures=[
            dict(
                index=d["index"], error=d.get("error", "nonconverged or nonnested fit")
            )
            for d in draws
            if d["statistic"] is None
        ],
    )


def correlated_task(tree, units, scenario, rng, fit_seed, task):
    """Compare both candidate models on independently generated paired histories."""
    rare = scenario.endswith("_rare")
    dependent = scenario.startswith("dependent")
    if dependent:
        q = np.array(
            [
                [0, 0.15, 0.15, 0],
                [1.2, 0, 0, 1.2],
                [1.2, 0, 0, 1.2],
                [0, 0.15, 0.15, 0.0],
            ]
        )
        if rare:
            q = np.array(
                [
                    [0, 0.3, 0.04, 0],
                    [0.8, 0, 0, 0.4],
                    [0.8, 0, 0, 1.2],
                    [0, 0.2, 0.1, 0.0],
                ]
            )
    else:
        forward, reverse = (0.08, 1.2) if rare else (0.7, 0.5)
        q = np.array(
            [
                [0, 0.6, forward, 0],
                [0.4, 0, 0, forward],
                [reverse, 0, 0, 0.6],
                [0, reverse, 0.4, 0.0],
            ]
        )
    q /= units
    np.fill_diagonal(q, -q.sum(axis=1))
    prior = np.kron([0.95, 0.05], [0.5, 0.5]) if rare else np.full(4, 0.25)
    states = event_history(tree, q, prior, rng)
    data = pd.DataFrame(
        {"X1": states[: tree.ntips] // 2, "X2": states[: tree.ntips] % 2}
    )
    # Preserve a fixed component-missingness pattern in every bootstrap draw.
    data.loc[::11, "X2"] = np.nan
    primary_seed, bootstrap_seed = fit_seed.spawn(2)
    fits, attempts, statistic = fit_pair(tree, data, prior, primary_seed)
    reconstruction = {
        model: tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
            data.iloc[::-1], model_fit=fit
        )["joint_posterior"].to_numpy()
        for model, fit in fits.items()
    }
    estimates, truth = {}, {}
    for i in range(4):
        for j in range(4):
            if i != j and q[i, j] > 0:
                estimates[f"dependent_q{i}{j}"] = (
                    fits["dependent"].qmatrix[i, j] * units
                )
                truth[f"dependent_q{i}{j}"] = q[i, j] * units
    estimates["likelihood_ratio"] = statistic
    delta_aic = 2 * (fits["dependent"].nparams - fits["independent"].nparams) - 2 * (
        fits["dependent"].log_likelihood - fits["independent"].log_likelihood
    )
    estimates["dependent_delta_AIC"] = delta_aic
    distances = np.zeros(tree.nnodes)
    for node in tree.traverse("preorder"):
        if not node.is_root():
            distances[node.idx] = distances[node.up.idx] + node.dist
    height = distances.max()
    ancestral = [
        dict(
            node=n.idx,
            depth=distances[n.idx] / height,
            true_state=int(states[n.idx]),
            independent=reconstruction["independent"][n.idx].tolist(),
            dependent=reconstruction["dependent"][n.idx].tolist(),
        )
        for n in tree[tree.ntips :]
    ]
    result = dict(
        estimates=estimates,
        truth=truth,
        converged=all(f.converged for f in fits.values()),
        boundary=any(f.boundary for f in fits.values()),
        attempts=attempts,
        model_status={
            m: dict(
                converged=f.converged,
                boundary=f.boundary,
                log_likelihood=f.log_likelihood,
            )
            for m, f in fits.items()
        },
        nested_statistic_available=statistic is not None,
        ancestral=ancestral,
        generating_prior=prior.tolist(),
    )
    # Quick mode checks the pipeline (nine draws cannot give p<.05). The
    # confirmation pilot uses 16 datasets/scenario and 49 draws each; retain
    # the coarse p resolution and finite calibration denominators explicitly.
    selected = task["replicate"] < (2 if tree.ntips == 24 else 16)
    if selected:
        if statistic is None:
            result["bootstrap"] = dict(
                nsims=0,
                failed=0,
                pvalue=None,
                pvalue_bounds=[0.0, 1.0],
                error="Observed model comparison failed convergence/nesting checks.",
            )
        else:
            result["bootstrap"] = bootstrap_comparison(
                tree,
                data,
                fits,
                statistic,
                prior,
                bootstrap_seed,
                task,
                9 if tree.ntips == 24 else 49,
            )
    return result


def score_correlated(group):
    """Score saved joint/component probabilities and retain bootstrap uncertainty."""
    from scipy.stats import binomtest

    output = {
        "datasets_with_ancestral_output": sum(bool(r.get("ancestral")) for r in group)
    }
    for depth in ["all", "deep", "recent"]:
        rows = [
            n
            for r in group
            for n in r.get("ancestral", [])
            if depth == "all"
            or (depth == "deep" and n["depth"] <= 0.5)
            or (depth == "recent" and n["depth"] > 0.5)
        ]
        section = {"n_nodes": len(rows)}
        if rows:
            joint_truth = np.array([n["true_state"] for n in rows])
            for model in ["independent", "dependent"]:
                p = np.array([n[model] for n in rows])
                for name, prob, target in [
                    ("joint", p, joint_truth),
                    ("X1", p.reshape(-1, 2, 2).sum(axis=2), joint_truth // 2),
                    ("X2", p.reshape(-1, 2, 2).sum(axis=1), joint_truth % 2),
                ]:
                    assigned = prob[np.arange(len(rows)), target]
                    section[model + "_" + name] = dict(
                        brier_score=float(
                            np.mean(
                                np.sum(
                                    (prob - np.eye(prob.shape[1])[target]) ** 2, axis=1
                                )
                            )
                        ),
                        misclassification=float(np.mean(prob.argmax(axis=1) != target)),
                        log_loss=float(-np.log(assigned).mean())
                        if (assigned > 0).all()
                        else None,
                        zero_probability_errors=int((assigned == 0).sum()),
                    )
        output[depth] = section
    # Selection precedes fitting. An outer-task failure must not disappear
    # from the calibration denominator or become an implicit non-rejection.
    selected_records = [
        r
        for r in group
        if r["task"]["replicate"] < (2 if r["task"]["ntips"] == 24 else 16)
    ]
    selected = [
        r.get(
            "bootstrap", dict(nsims=0, failed=0, pvalue=None, pvalue_bounds=[0.0, 1.0])
        )
        for r in selected_records
    ]
    complete = [b for b in selected if b.get("pvalue") is not None]
    calibration = dict(
        n_selected=len(selected),
        n_complete=len(complete),
        missing_outer_results=sum("bootstrap" not in r for r in selected_records),
        bootstrap_draws=sum(b["nsims"] for b in selected),
        failed_draws=sum(b["failed"] for b in selected),
        definite_rejections=sum(b["pvalue_bounds"][1] < 0.05 for b in selected),
        possible_rejections=sum(b["pvalue_bounds"][0] < 0.05 for b in selected),
        complete_rejections=sum(b["pvalue"] < 0.05 for b in complete),
    )
    if complete:
        ci = binomtest(
            calibration["complete_rejections"], len(complete)
        ).proportion_ci()
        calibration["complete_rejection_fraction"] = calibration[
            "complete_rejections"
        ] / len(complete)
        calibration["complete_rejection_interval_95"] = [ci.low, ci.high]
    output["bootstrap_pilot"] = calibration
    return output
