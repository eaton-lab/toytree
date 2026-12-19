"""Compare saved paired-CTMC reconstructions with known generating parameters.

This postprocessing diagnostic never refits a dataset. It regenerates the exact
study realization, checks ancestral truth and both saved fitted likelihoods,
and evaluates a separate log-domain message implementation at the generating Q.
The oracle uses simulation truth unavailable in an empirical analysis. It is a
reference for parameter-estimation costs, not an additional candidate model.
"""

import argparse
import hashlib
import inspect
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp

from validation.pcm_inference.analysis.audit_correlated import selected_attempts
from validation.pcm_inference.correlated_validation import event_history
from validation.pcm_inference.run_validation import provenance, task_tree

MODELS = ("independent", "dependent", "independent_rare", "dependent_rare")


def fixed_q_messages(tree, q, prior, evidence):
    """Evaluate fixed-Q likelihood and marginals without production pruning."""
    with np.errstate(divide="ignore"):
        local = np.log(evidence)
        root_log_prior = np.log(prior)
    transitions, messages = {}, {}
    inside = local.copy()
    for node in tree.traverse("postorder"):
        for child in node.children:
            transition = expm(q * child.dist)
            if not np.isfinite(transition).all() or transition.min() < -1e-12:
                raise ValueError("Invalid independent matrix exponential.")
            # Only signed matrix-exponential roundoff is removed; zero remains
            # impossible, with no lower probability floor or row renormalization.
            with np.errstate(divide="ignore"):
                transitions[child.idx] = np.log(np.maximum(transition, 0.0))
            messages[child.idx] = logsumexp(
                transitions[child.idx] + inside[child.idx][None, :], axis=1
            )
            inside[node.idx] += messages[child.idx]
    likelihood = float(logsumexp(root_log_prior + inside[-1]))
    if not np.isfinite(likelihood):
        return likelihood, None
    outside = np.full_like(inside, -np.inf)
    outside[-1] = root_log_prior
    for node in tree.traverse("preorder"):
        for child in node.children:
            context = outside[node.idx] + local[node.idx]
            for sibling in node.children:
                if sibling is not child:
                    context = context + messages[sibling.idx]
            outside[child.idx] = logsumexp(
                context[:, None] + transitions[child.idx], axis=0
            )
    weights = outside + inside
    posterior = np.exp(weights - logsumexp(weights, axis=1, keepdims=True))
    return likelihood, posterior


def fitted_q(record, model):
    """Recover the selected fitted Q from recorded direct-rate group order."""
    rates = np.exp(selected_attempts(record["attempts"])[model][1]["log_rates"])
    q = np.zeros((4, 4))
    if model == "independent":
        yg, xg, yl, xl = rates
        q[:] = [[0, yg, xg, 0], [yl, 0, 0, xg], [xl, 0, 0, yg], [0, xl, yl, 0]]
    else:
        for (i, j), value in zip(
            [(0, 1), (0, 2), (1, 0), (1, 3), (2, 0), (2, 3), (3, 1), (3, 2)],
            rates,
        ):
            q[i, j] = value
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def evaluate_record(record):
    """Verify regenerated data against saved truth, likelihoods and posteriors."""
    task = record["task"]
    streams = np.random.SeedSequence(task["seed"]).spawn(3)
    tree_seed = int(np.random.default_rng(streams[1]).integers(2**31))
    tree, units, shape = task_tree(task["ntips"], task["replicate"], tree_seed)
    if units != record["branch_units"] or shape != record["shape"]:
        raise ValueError("Regenerated tree configuration differs from the saved task.")
    q = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            if i != j:
                q[i, j] = record["truth"].get(f"dependent_q{i}{j}", 0.0) / units
    np.fill_diagonal(q, -q.sum(axis=1))
    prior = np.array(record["generating_prior"])
    states = event_history(tree, q, prior, np.random.default_rng(streams[0]))
    rows = record["ancestral"]
    if [r["node"] for r in rows] != list(range(tree.ntips, tree.nnodes)) or any(
        states[r["node"]] != r["true_state"] for r in rows
    ):
        raise ValueError("Regenerated ancestral truth differs from the saved task.")
    evidence = np.ones((tree.nnodes, 4))
    for tip in range(tree.ntips):
        evidence[tip] = 0.0
        if tip % 11 == 0:
            first = 2 * (states[tip] // 2)
            evidence[tip, first : first + 2] = 1.0
        else:
            evidence[tip, states[tip]] = 1.0
    _, posterior = fixed_q_messages(tree, q, prior, evidence)
    result = dict(id=task["id"], shape=shape, converged=record["converged"], nodes=[])
    result["maximum_fitted_loglik_difference"] = 0.0
    result["maximum_fitted_posterior_difference"] = 0.0
    for model in ("independent", "dependent"):
        likelihood, fitted = fixed_q_messages(
            tree, fitted_q(record, model), prior, evidence
        )
        expected = selected_attempts(record["attempts"])[model][0]["log_likelihood"]
        ld = abs(likelihood - expected)
        pd = float(np.max(np.abs(fitted[tree.ntips :] - [r[model] for r in rows])))
        if ld > 1e-7 or pd > 1e-7:
            raise ValueError(
                f"Regenerated fitted outputs disagree: {task['id']} {model}: {ld}, {pd}"
            )
        result["maximum_fitted_loglik_difference"] = max(
            result["maximum_fitted_loglik_difference"], ld
        )
        result["maximum_fitted_posterior_difference"] = max(
            result["maximum_fitted_posterior_difference"], pd
        )
    for row in rows:
        result["nodes"].append(dict(**row, oracle=posterior[row["node"]].tolist()))
    return result


def summarize(records):
    """Report paired oracle contrasts with both node and dataset weighting."""
    result = dict(datasets=len(records), task_errors=sum("error" in r for r in records))
    result["converged_pairs"] = sum(r.get("converged", False) for r in records)
    result["maximum_fitted_loglik_difference"] = max(
        (r.get("maximum_fitted_loglik_difference", 0) for r in records), default=0
    )
    result["maximum_fitted_posterior_difference"] = max(
        (r.get("maximum_fitted_posterior_difference", 0) for r in records), default=0
    )
    result["ancestral_nodes"] = sum(len(r.get("nodes", [])) for r in records)
    for model in ("oracle", "independent", "dependent"):
        node_scores, dataset_scores = [], []
        for record in records:
            values = [
                sum(
                    (p - (i == node["true_state"])) ** 2
                    for i, p in enumerate(node[model])
                )
                for node in record.get("nodes", [])
            ]
            if values:
                node_scores.extend(values)
                dataset_scores.append(float(np.mean(values)))
        result[model] = dict(
            node_weighted_joint_brier=float(np.mean(node_scores))
            if node_scores
            else None,
            dataset_weighted_joint_brier=float(np.mean(dataset_scores))
            if dataset_scores
            else None,
        )
    return result


def run(scores_path, cache):
    """Require the full scored design, preserving failed tasks in summaries."""
    scores = json.loads(scores_path.read_text())
    config, source = scores["config"], scores["provenance"]
    groups = {}
    for model in MODELS:
        records = []
        for replicate in range(config["repetitions"]):
            identity = f"correlated/{model}/{replicate}"
            seed = int.from_bytes(
                hashlib.sha256(f"{config['seed']}/{identity}".encode()).digest()[:8],
                "little",
            )
            task = dict(
                id=identity,
                suite="correlated",
                model=model,
                replicate=replicate,
                ntips=config["ntips"],
                seed=seed,
                provenance=source,
            )
            key = hashlib.sha256(json.dumps(task, sort_keys=True).encode()).hexdigest()
            record = json.loads((cache / f"{key}.json").read_text())
            if not all(record["task"].get(k) == v for k, v in task.items()):
                raise ValueError(
                    "Saved task identity conflicts with the scored design."
                )
            records.append(
                dict(error=record["error"])
                if "error" in record
                else evaluate_record(record)
            )
        groups[model] = summarize(records)
    return dict(
        meaning=(
            "Known-generating-parameter oracle; not an empirical estimator, "
            "R comparison, or a refit."
        ),
        limitations=(
            "Finite simulation averages can favor another predictor. All saved "
            "ancestral outputs are retained, including nonconverged fits. "
            "Oracle contrasts describe parameter-estimation and "
            "model-misspecification costs together; they do not establish "
            "a causal decomposition."
        ),
        config=config,
        fit_provenance=source,
        oracle_runtime_provenance=provenance(),
        postprocessing_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        regeneration_sha256=hashlib.sha256(
            (inspect.getsource(task_tree) + inspect.getsource(event_history)).encode()
        ).hexdigest(),
        summaries=groups,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.scores, args.cache)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["summaries"], indent=2))
