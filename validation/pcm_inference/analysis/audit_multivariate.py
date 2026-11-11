"""Audit saved Gaussian fits with independent edge quadrature and conditioning.

This postprocessor never fits parameters. It lives outside the fit-source hash
and reports its own source digest, so auditing does not invalidate fit caches.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import block_diag

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from validation.pcm_inference.multivariate_validation import (  # noqa: E402
    independent_realization,
    scenario_parameters,
)
from validation.inference_cleanup.import_snapshot import load_snapshot
path_covariance = load_snapshot('validation.pcm_inference.references').path_covariance  # noqa: E402
from validation.pcm_inference.run_validation import task_tree, write_json  # noqa: E402


def gaussian_reference(tree, observed, diffusion, alpha, root, error):
    """Evaluate fixed parameters from separately integrated edge innovations."""
    n, p = observed.shape
    if not alpha.any() and not error.any():
        kernel = path_covariance(tree, all_nodes=True)
        tip = kernel[:n, :n]
        residual = observed - root
        solved = np.linalg.solve(tip, residual)
        sign_k, ld_k = np.linalg.slogdet(tip)
        sign_r, ld_r = np.linalg.slogdet(diffusion)
        if sign_k <= 0 or sign_r <= 0:
            raise ValueError("Nonpositive covariance determinant")
        ll = -0.5 * (
            n * p * np.log(2 * np.pi)
            + p * ld_k
            + n * ld_r
            + np.trace(np.linalg.solve(diffusion, residual.T @ solved))
        )
        cross = kernel[:, :n]
        mean = root + cross @ solved
        variance = np.diag(kernel) - np.einsum(
            "ij,ji->i", cross, np.linalg.solve(tip, cross.T)
        )
        covariance = variance[:, None, None] * diffusion
        return float(ll), mean, covariance
    propagation = np.zeros((tree.nnodes * p, (tree.nnodes - 1) * p))
    blocks, cache = [], {}
    for node in tree[:-1]:
        if node.dist not in cache:
            cache[node.dist] = quad_vec(
                lambda t: np.exp(-alpha * t)[:, None]
                * diffusion
                * np.exp(-alpha * t)[None, :],
                0.0,
                node.dist,
                epsabs=1e-12,
                epsrel=1e-12,
            )[0]
        blocks.append(cache[node.dist])
    for node in tree:
        elapsed, cursor = 0.0, node
        while cursor.up is not None:
            propagation[
                node.idx * p : (node.idx + 1) * p, cursor.idx * p : (cursor.idx + 1) * p
            ] = np.diag(np.exp(-alpha * elapsed))
            elapsed += cursor.dist
            cursor = cursor.up
    full = propagation @ block_diag(*blocks) @ propagation.T
    tip = full[: n * p, : n * p] + block_diag(*error)
    residual = (observed - root).ravel()
    sign, logdet = np.linalg.slogdet(tip)
    if sign <= 0:
        raise ValueError("Nonpositive covariance determinant")
    solved = np.linalg.solve(tip, residual)
    ll = -0.5 * (n * p * np.log(2 * np.pi) + logdet + residual @ solved)
    cross = full[:, : n * p]
    mean = (np.tile(root, tree.nnodes) + cross @ solved).reshape(-1, p)
    conditioned = full - cross @ np.linalg.solve(tip, cross.T)
    covariance = np.array(
        [
            conditioned[i * p : (i + 1) * p, i * p : (i + 1) * p]
            for i in range(tree.nnodes)
        ]
    )
    return float(ll), mean, covariance


def audit_record(record):
    """Regenerate the declared dataset and check fitted density and node moments."""
    task = record["task"]
    streams = np.random.SeedSequence(task["seed"]).spawn(3)
    tree_seed = int(np.random.default_rng(streams[1]).integers(2**31))
    tree, units, shape = task_tree(task["ntips"], task["replicate"], tree_seed)
    if units != record["branch_units"] or shape != record["shape"]:
        raise ValueError("Saved tree configuration does not match its task")
    config = scenario_parameters(tree, units, task["model"], task["replicate"])
    truth, observed, oracle_mean, oracle_cov = independent_realization(
        tree,
        config["diffusion"],
        config["alpha"],
        config["root"],
        config["error"],
        np.random.default_rng(streams[0]),
    )
    np.testing.assert_array_equal(observed, record["observations"])
    for key, reference in [
        ("R_truth", config["diffusion"]),
        ("alpha_truth", config["alpha"]),
        ("root_truth", config["root"]),
        ("error_cov", config["error"]),
    ]:
        np.testing.assert_array_equal(record[key], reference)
    ll, mean, cov = gaussian_reference(
        tree,
        observed,
        np.asarray(record["R_estimate"]),
        np.asarray(record["alpha_estimate"]),
        np.asarray(record["root_estimate"]),
        config["error"],
    )
    likelihood_error = abs(ll - record["log_likelihood"])
    if likelihood_error > 1e-7:
        raise ValueError(f"Saved likelihood differs by {likelihood_error:g}")
    rows = record.get("ancestral", [])
    if not record.get("reconstruction_error") and len(rows) != tree.nnodes - tree.ntips:
        raise ValueError("Missing ancestral node rows")
    if len({row["node"] for row in rows}) != len(rows):
        raise ValueError("Duplicate ancestral node rows")
    if rows and {row["node"] for row in rows} != set(range(tree.ntips, tree.nnodes)):
        raise ValueError("Incorrect ancestral node identities")
    mean_error, covariance_error = 0.0, 0.0
    for row in rows:
        idx = row["node"]
        if row["is_root"] != tree[idx].is_root():
            raise ValueError("Incorrect root classification")
        np.testing.assert_array_equal(row["truth"], truth[idx])
        np.testing.assert_allclose(
            row["oracle_mean"], oracle_mean[idx], atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            row["oracle_covariance"], oracle_cov[idx], atol=1e-12, rtol=0
        )
        mean_error = max(
            mean_error, float(np.max(np.abs(np.asarray(row["mean"]) - mean[idx])))
        )
        covariance_error = max(
            covariance_error,
            float(np.max(np.abs(np.asarray(row["covariance"]) - cov[idx]))),
        )
    if mean_error > 1e-7 or covariance_error > 1e-7:
        raise ValueError(
            "Saved conditional moments do not match independent conditioning"
        )
    starts = [
        s for s in record["optimizer_starts"] if s.get("log_likelihood") is not None
    ]
    if abs(max(s["log_likelihood"] for s in starts) - record["log_likelihood"]) > 1e-7:
        raise ValueError("Reported fit does not maximize its recorded candidates")
    return dict(
        log_likelihood_absolute_error=likelihood_error,
        ancestral_mean_absolute_error=mean_error,
        ancestral_covariance_absolute_error=covariance_error,
        n_ancestral_nodes=len(rows),
        converged=record["converged"],
    )


def run(scores_path, cache):
    """Audit precisely the task set declared by a saved scoring report."""
    scores = json.loads(Path(scores_path).read_text())
    results, errors = [], []
    for key in sorted(scores["summaries"]):
        if not key.startswith("multivariate/"):
            continue
        scenario = key.split("/", 1)[1]
        for replicate in range(scores["config"]["repetitions"]):
            identity = f"multivariate/{scenario}/{replicate}"
            seed = int.from_bytes(
                hashlib.sha256(
                    f"{scores['config']['seed']}/{identity}".encode()
                ).digest()[:8],
                "little",
            )
            task = dict(
                id=identity,
                suite="multivariate",
                model=scenario,
                replicate=replicate,
                ntips=scores["config"]["ntips"],
                seed=seed,
                provenance=scores["provenance"],
            )
            digest = hashlib.sha256(
                json.dumps(task, sort_keys=True).encode()
            ).hexdigest()
            record = json.loads((Path(cache) / f"{digest}.json").read_text())
            if any(record["task"].get(k) != v for k, v in task.items()):
                raise ValueError("Task provenance mismatch")
            if "R_estimate" not in record:
                errors.append(
                    dict(
                        task=identity, error=record.get("error", "No fitted covariance")
                    )
                )
            else:
                results.append(audit_record(record))
    fields = [
        "log_likelihood_absolute_error",
        "ancestral_mean_absolute_error",
        "ancestral_covariance_absolute_error",
    ]
    return dict(
        kind="independent fixed-parameter audit; no refitting",
        score_file=str(scores_path),
        fit_provenance=scores["provenance"],
        fit_commit=scores["git_commit"],
        audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        n_fits_checked=len(results),
        n_unfitted_tasks=len(errors),
        unfitted_tasks=errors,
        n_ancestral_nodes=sum(r["n_ancestral_nodes"] for r in results),
        maximum_errors={
            field: max((r[field] for r in results), default=None) for field in fields
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument(
        "--cache", type=Path, default=ROOT / "validation/pcm_inference/cache-v1"
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = run(args.scores, args.cache)
    write_json(args.output, report)
    print(json.dumps(report, indent=2))
