"""Independently audit saved paired-CTMC comparisons and summarize tree shapes.

This postprocessing module is outside the fit-source hash. Its own SHA256 is
recorded in the output; changing an audit never requires refitting datasets.
Run only after the frozen runner has produced complete confirmation scores.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

MODELS = ("independent", "dependent", "independent_rare", "dependent_rare")
SHAPES = ("balanced", "asymmetric", "star", "non_ultrametric")


def selected_attempts(attempts):
    """Check each recorded winner and return the last attempt for each model."""
    selected = {}
    for attempt in attempts:
        starts = [
            s
            for s in attempt["optimizer_starts"]
            if s["log_likelihood"] is not None and math.isfinite(s["log_likelihood"])
        ]
        if not starts:
            raise ValueError("A returned fit has no finite optimizer candidate.")
        best = max(starts, key=lambda s: s["log_likelihood"])
        if (
            best["log_likelihood"] != attempt["log_likelihood"]
            or best["converged"] != attempt["converged"]
        ):
            raise ValueError("Recorded fit is inconsistent with its best start.")
        selected[attempt["model"]] = (attempt, best)
    if set(selected) != {"independent", "dependent"}:
        raise ValueError("A comparison needs both candidate models.")
    return selected


def statistic_from_attempts(attempts):
    """Independently reconstruct the study's convergence and nesting decision."""
    selected = selected_attempts(attempts)
    independent, dependent = [selected[m][0] for m in ["independent", "dependent"]]
    difference = dependent["log_likelihood"] - independent["log_likelihood"]
    if not (independent["converged"] and dependent["converged"]) or difference < -1e-7:
        return None
    return max(0.0, 2 * difference)


def null_fingerprint(record):
    """Rebuild the independent Q and prescribed missingness from saved fits."""
    best = selected_attempts(record["attempts"])["independent"][1]
    # Independent group order follows joint order 00, 01, 10, 11:
    # y gain, x gain, y loss, x loss. No fitter or generator is imported.
    y_gain, x_gain, y_loss, x_loss = np.exp(best["log_rates"])
    q = np.array(
        [
            [0, y_gain, x_gain, 0],
            [y_loss, 0, 0, x_gain],
            [x_loss, 0, 0, y_gain],
            [0, x_loss, y_loss, 0.0],
        ]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    missing = np.zeros((record["task"]["ntips"], 2), dtype=bool)
    missing[::11, 1] = True
    prior = np.array(record["generating_prior"], dtype=float)
    return hashlib.sha256(q.tobytes() + prior.tobytes() + missing.tobytes()).hexdigest()


def audit_bootstrap(record, directory):
    """Check every saved draw, null identity and failed-draw probability bounds."""
    reported = record["bootstrap"]
    observed = statistic_from_attempts(record["attempts"])
    if observed is None:
        if reported["nsims"] != 0 or reported["pvalue_bounds"] != [0.0, 1.0]:
            raise ValueError("An invalid observed comparison needs unresolved bounds.")
        return 0
    expected_n = 9 if record["task"]["ntips"] == 24 else 49
    if reported["nsims"] != expected_n:
        raise ValueError("Bootstrap draw count differs from the study protocol.")
    expected_files = {f"bootstrap-{i:03d}.json" for i in range(expected_n)}
    if {p.name for p in directory.glob("bootstrap-*.json")} != expected_files:
        raise ValueError("Saved bootstrap files differ from the planned draw set.")
    fingerprint = null_fingerprint(record)
    failures = exceedances = 0
    for index in range(expected_n):
        draw = json.loads((directory / f"bootstrap-{index:03d}.json").read_text())
        if draw["index"] != index or draw["null_fingerprint"] != fingerprint:
            raise ValueError("Bootstrap index or generating-null identity differs.")
        statistic = (
            None if "error" in draw else statistic_from_attempts(draw["attempts"])
        )
        if statistic != draw["statistic"]:
            raise ValueError("Saved bootstrap statistic disagrees with its fits.")
        failures += statistic is None
        exceedances += statistic is not None and statistic >= observed
    bounds = [
        (exceedances + 1) / (expected_n + 1),
        (exceedances + failures + 1) / (expected_n + 1),
    ]
    expected_p = bounds[0] if not failures else None
    if (
        reported["failed"] != failures
        or reported["exceedances"] != exceedances
        or reported["pvalue_bounds"] != bounds
        or reported["pvalue"] != expected_p
        or reported["observed_statistic"] != observed
    ):
        raise ValueError("Bootstrap summary dropped or misclassified a saved draw.")
    return expected_n


def summarize(records):
    """Keep dataset denominators and report both node- and dataset-weighted scores."""
    eligible = [
        r
        for r in records
        if "error" not in r and r.get("nested_statistic_available", False)
    ]
    selected = [
        r
        for r in records
        if r["task"]["replicate"] < (2 if r["task"]["ntips"] == 24 else 16)
    ]
    bounds = [r.get("bootstrap", {}).get("pvalue_bounds", [0.0, 1.0]) for r in selected]
    output = dict(
        datasets=len(records),
        converged_pairs=sum(r.get("converged", False) for r in records),
        boundary_pairs=sum(r.get("boundary", False) for r in records),
        task_errors=sum("error" in r for r in records),
        valid_comparisons=len(eligible),
        unresolved_comparisons=len(records) - len(eligible),
        dependent_AIC_wins=sum(
            r["estimates"]["dependent_delta_AIC"] < 0 for r in eligible
        ),
        dependent_AIC_ties=sum(
            r["estimates"]["dependent_delta_AIC"] == 0 for r in eligible
        ),
        bootstrap_selected=len(selected),
        bootstrap_definite_rejections=sum(b[1] < 0.05 for b in bounds),
        bootstrap_possible_rejections=sum(b[0] < 0.05 for b in bounds),
        bootstrap_complete=sum(
            r.get("bootstrap", {}).get("pvalue") is not None for r in selected
        ),
        bootstrap_missing_outer_results=sum("bootstrap" not in r for r in selected),
        bootstrap_failed_draws=sum(
            r.get("bootstrap", {}).get("failed", 0) for r in selected
        ),
    )
    # Resumed bootstrap-task timers omit work checkpointed before a restart.
    # Nonbootstrap records time a complete two-fit/reconstruction pipeline.
    timings = [
        r["seconds"]
        for r in records
        if "error" not in r
        and "seconds" in r
        and r["task"]["replicate"] >= (2 if r["task"]["ntips"] == 24 else 16)
    ]
    output["unbootstrapped_dataset_seconds"] = dict(
        n=len(timings),
        median=float(np.median(timings)) if timings else None,
        minimum=min(timings) if timings else None,
        maximum=max(timings) if timings else None,
    )
    node_scores = {m: [] for m in ["independent", "dependent"]}
    dataset_differences = []
    for record in records:
        means = {}
        for model in node_scores:
            scores = []
            for node in record.get("ancestral", []):
                if node["true_state"] not in range(4):
                    raise ValueError("Invalid generating joint ancestral state.")
                probabilities = node[model]
                if (
                    len(probabilities) != 4
                    or any(p < 0 or not math.isfinite(p) for p in probabilities)
                    or not math.isclose(sum(probabilities), 1, abs_tol=1e-10, rel_tol=0)
                ):
                    raise ValueError("Invalid joint ancestral probability vector.")
                scores.append(
                    math.fsum(
                        (p - (i == node["true_state"])) ** 2
                        for i, p in enumerate(probabilities)
                    )
                )
            node_scores[model].extend(scores)
            if scores:
                means[model] = math.fsum(scores) / len(scores)
        if means:
            dataset_differences.append(means["dependent"] - means["independent"])
    output["ancestral_nodes"] = len(node_scores["independent"])
    for model, values in node_scores.items():
        output[model + "_node_weighted_joint_brier"] = (
            math.fsum(values) / len(values) if values else None
        )
    output["datasets_with_ancestral_output"] = len(dataset_differences)
    output["dataset_mean_joint_brier_difference_D_minus_I"] = (
        math.fsum(dataset_differences) / len(dataset_differences)
        if dataset_differences
        else None
    )
    return output


def audit(scores_path, cache):
    """Require the complete scored design and independently audit its raw records."""
    scores = json.loads(scores_path.read_text())
    config, source = scores["config"], scores["provenance"]
    expected = {
        f"correlated/{m}/{i}" for m in MODELS for i in range(config["repetitions"])
    }
    records, paths = {}, {}
    for path in cache.glob("*.json"):
        record = json.loads(path.read_text())
        task = record.get("task", {})
        identity = task.get("id")
        if (
            identity not in expected
            or task.get("provenance") != source
            or task.get("ntips") != config["ntips"]
        ):
            continue
        seed = int.from_bytes(
            hashlib.sha256(f"{config['seed']}/{identity}".encode()).digest()[:8],
            "little",
        )
        if task["seed"] != seed:
            continue
        if (
            task.get("suite") != "correlated"
            or identity != f"correlated/{task['model']}/{task['replicate']}"
        ):
            raise ValueError("Task identity fields conflict.")
        shape = SHAPES[task["replicate"] % 4]
        if record.get("shape", shape) != shape:
            raise ValueError("Recorded tree shape differs from the study design.")
        if identity in records:
            raise ValueError(f"Duplicate task identity: {identity}")
        records[identity], paths[identity] = record, path
    if set(records) != expected:
        raise ValueError(
            f"Incomplete design: {len(expected-set(records))} datasets missing."
        )
    audited_draws = 0
    for identity, record in records.items():
        if "error" in record:
            continue
        selected = selected_attempts(record["attempts"])
        delta = (
            selected["dependent"][0]["log_likelihood"]
            - selected["independent"][0]["log_likelihood"]
        )
        if record["estimates"]["dependent_delta_AIC"] != 8 - 2 * delta:
            raise ValueError(
                "Recorded AIC contrast disagrees with candidate likelihoods."
            )
        expected_nodes = (
            range(config["ntips"], config["ntips"] + 1)
            if SHAPES[record["task"]["replicate"] % 4] == "star"
            else range(config["ntips"], 2 * config["ntips"] - 1)
        )
        if sorted(n["node"] for n in record["ancestral"]) != list(expected_nodes):
            raise ValueError("Ancestral scoring nodes differ from the study design.")
        statistic = statistic_from_attempts(record["attempts"])
        if statistic != record["estimates"]["likelihood_ratio"] or record[
            "nested_statistic_available"
        ] != (statistic is not None):
            raise ValueError(
                "Observed comparison disagrees with its optimizer records."
            )
        if "bootstrap" in record:
            audited_draws += audit_bootstrap(record, paths[identity].with_suffix(""))
        elif record["task"]["replicate"] < (2 if config["ntips"] == 24 else 16):
            raise ValueError("A selected successful task has no bootstrap result.")
    result = dict(
        fit_provenance=source,
        fit_git_commit=scores["git_commit"],
        config=config,
        audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        numpy_version=np.__version__,
        audited_bootstrap_draws=audited_draws,
        scope="Complete saved design; fixed-Q R parity is a separate test gate.",
        interpretation=[
            "Negative paired Brier differences favor the dependent reconstruction.",
            "Node and dataset weighting answer different recovery questions.",
            "Nodes within a tree are correlated; no node-level intervals are implied.",
            "Rejection bounds retain failures and are not confidence intervals.",
            "AIC wins require valid comparisons; unresolved cases remain counted.",
            "Ancestral scores include all available reconstructions, even failed fits.",
            "Timing covers complete nonbootstrap fit/reconstruction tasks only.",
            "Resumed bootstrap-task timers omit earlier work; no total CPU claim.",
        ],
        summaries={},
    )
    for model in MODELS:
        group = [r for r in records.values() if r["task"]["model"] == model]
        entry = summarize(group)
        entry["by_shape"] = {
            shape: summarize(
                [r for r in group if SHAPES[r["task"]["replicate"] % 4] == shape]
            )
            for shape in SHAPES
        }
        reported = scores["summaries"]["correlated/" + model]["correlated_diagnostics"][
            "all"
        ]
        for candidate in ["independent", "dependent"]:
            value = entry[candidate + "_node_weighted_joint_brier"]
            if value is not None and not math.isclose(
                value,
                reported[candidate + "_joint"]["brier_score"],
                rel_tol=0,
                abs_tol=1e-12,
            ):
                raise ValueError(
                    "Independent Brier calculation disagrees with runner scores."
                )
        result["summaries"][model] = entry
    return result


def main():
    """Write a compact postprocessing report without calling any inference method."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.scores, args.cache)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(
        f"Audited {result['audited_bootstrap_draws']} saved bootstrap comparisons: "
        f"{args.output}"
    )


if __name__ == "__main__":
    main()
