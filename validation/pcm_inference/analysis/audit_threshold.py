"""Audit saved threshold draws, interval support and summaries without refitting."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

import toytree


def audit_record(record):
    """Check archive integrity and independently summarize retained posterior draws."""
    archive = Path(record["draw_archive"]["path"])
    if (
        hashlib.sha256(archive.read_bytes()).hexdigest()
        != record["draw_archive"]["sha256"]
    ):
        raise ValueError("Posterior archive checksum differs.")
    tree = toytree.tree(record["newick"])
    result = dict(
        n_posterior_fits=0,
        n_ancestral_nodes=0,
        n_scalar_liability_draws=0,
        max_mean_difference=0.0,
        max_interval_difference=0.0,
        max_probability_difference=0.0,
        incomplete_fits=0,
    )
    with np.load(archive, allow_pickle=False) as saved:
        groups = saved["node_groups"]
        observed = saved["observed"]
        for node in tree[:-1]:
            if node.dist == 0 and groups[node.idx] != groups[node.up.idx]:
                raise ValueError("A zero edge does not share its liability group.")
        if len(np.unique(groups)) != 1 + sum(node.dist > 0 for node in tree[:-1]):
            raise ValueError(
                "Liability groups do not match exact zero-edge contraction."
            )
        if len(groups) != tree.nnodes:
            raise ValueError("Node-group map has an incompatible length.")
        for prefix, posterior in [
            ("", record["posterior"]),
            ("alternate_", record.get("alternate_posterior")),
        ]:
            if posterior is None:
                continue
            liabilities = saved[prefix + "group_liabilities"]
            cuts = saved[prefix + "thresholds"]
            labels = record["state_labels"]
            if cuts.shape[-1] != len(labels) - 1:
                raise ValueError(
                    "Threshold count differs from the declared state order."
                )
            expected_draws = len(saved["sample_steps"])
            if liabilities.shape[:2] != (len(posterior["chain_seeds"]), expected_draws):
                raise ValueError("Posterior shape does not match chain metadata.")
            for chain, status in enumerate(posterior["chain_diagnostics"]):
                retained = status["retained_draws"]
                if not np.isfinite(liabilities[chain, :retained]).all():
                    raise ValueError("Nonfinite values occur in completed draws.")
                if not np.isnan(liabilities[chain, retained:]).all():
                    raise ValueError(
                        "Missing chain iterations are not NaN placeholders."
                    )
                if not np.isfinite(cuts[chain, :retained]).all():
                    raise ValueError("Nonfinite threshold in a completed draw.")
                if np.any(cuts[chain, :retained, 0] != 0) or np.any(
                    np.diff(cuts[chain, :retained], axis=-1) <= 0
                ):
                    raise ValueError("Threshold identification/order is violated.")
                for node in np.flatnonzero(np.isfinite(observed)):
                    state = int(observed[node])
                    values = liabilities[chain, :retained, groups[node]]
                    lower = -np.inf if state == 0 else cuts[chain, :retained, state - 1]
                    upper = (
                        np.inf
                        if state == cuts.shape[-1]
                        else cuts[chain, :retained, state]
                    )
                    if np.any(values < lower) or np.any(values >= upper):
                        raise ValueError("An observed category interval is violated.")
                result["n_scalar_liability_draws"] += retained * liabilities.shape[-1]
            if not posterior["complete"]:
                result["incomplete_fits"] += 1
                continue
            result["n_posterior_fits"] += 1
            scale = np.sqrt(record["branch_units"])
            for row in posterior["ancestral"]:
                node = row["node"]
                values = liabilities[:, :, groups[node]]
                expected = values.mean() / scale
                result["max_mean_difference"] = max(
                    result["max_mean_difference"], abs(expected - row["mean"])
                )
                interval = np.quantile(values, [0.025, 0.975]) / scale
                result["max_interval_difference"] = max(
                    result["max_interval_difference"],
                    float(
                        np.max(
                            np.abs(interval - np.array([row["lower"], row["upper"]]))
                        )
                    ),
                )
                for state, probability in enumerate(row["probabilities"]):
                    lower = -np.inf if state == 0 else cuts[:, :, state - 1]
                    upper = np.inf if state == cuts.shape[-1] else cuts[:, :, state]
                    expected = np.mean((values >= lower) & (values < upper))
                    result["max_probability_difference"] = max(
                        result["max_probability_difference"],
                        abs(expected - probability),
                    )
                if saved["truth_liabilities"][node] / scale != row["truth_liability"]:
                    raise ValueError("Archived truth differs from scored truth.")
                result["n_ancestral_nodes"] += 1
            for parameter, quantity in [
                ("root", "root_liability"),
                ("gap", "threshold[1]"),
            ]:
                if parameter not in posterior["estimates"]:
                    continue
                values = (
                    liabilities[:, :, groups[-1]]
                    if parameter == "root"
                    else cuts[:, :, 1]
                )
                expected = values.mean() / scale
                result["max_mean_difference"] = max(
                    result["max_mean_difference"],
                    abs(expected - posterior["estimates"][parameter]),
                )
                interval = np.quantile(values, [0.025, 0.975])
                reported = posterior["parameter_summary"][quantity]
                result["max_interval_difference"] = max(
                    result["max_interval_difference"],
                    float(
                        np.max(
                            np.abs(
                                interval
                                - np.array([reported["lower"], reported["upper"]])
                            )
                        )
                    )
                    / scale,
                )
            for name, row in posterior["sbc_ranks"].items():
                chain = np.arange(liabilities.shape[0])
                indices = posterior["sbc_draw_indices"]
                if name == "root":
                    values, truth = (
                        liabilities[chain, indices, groups[-1]],
                        saved["truth_liabilities"][-1],
                    )
                elif name == "log_gap":
                    values, truth = (
                        np.log(cuts[chain, indices, 1]),
                        np.log(record["truth_cuts"][1]),
                    )
                else:
                    values, truth = (
                        liabilities[chain, indices, groups[tree.ntips]],
                        saved["truth_liabilities"][tree.ntips],
                    )
                lower = int(np.sum(values < truth))
                ties = int(np.sum(values == truth))
                if not lower <= row["rank"] <= lower + ties or ties != row["ties"]:
                    raise ValueError(
                        "Stored SBC rank differs from archived chain draws."
                    )
    if any(value > 1e-10 for key, value in result.items() if key.startswith("max_")):
        raise ValueError(f"Saved summary differs from archived draws: {result}")
    return result


def main():
    """Select saved tasks by report provenance and mode, then write a compact audit."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = json.loads(args.report.read_text())
    selected = []
    for path in sorted(args.cache.glob("*.json")):
        record = json.loads(path.read_text())
        task = record["task"]
        if (
            task["suite"] == "threshold"
            and task["ntips"] == report["config"]["ntips"]
            and task["provenance"] == report["provenance"]
        ):
            selected.append(record)
    expected = {
        f"{key}/{rep}"
        for key in report["summaries"]
        for rep in range(report["config"]["repetitions"])
    }
    if {r["task"]["id"] for r in selected} != expected or len(selected) != len(
        expected
    ):
        raise ValueError("Saved tasks do not exactly match the report configuration.")
    totals = {}
    errors = []
    for record in selected:
        if "draw_archive" not in record:
            errors.append(
                dict(task=record["task"]["id"], error=record.get("error", "No archive"))
            )
            continue
        result = audit_record(record)
        for key, value in result.items():
            totals[key] = (
                max(totals.get(key, 0), value)
                if key.startswith("max_")
                else totals.get(key, 0) + value
            )
    output = dict(
        fit_commit=report["git_commit"],
        provenance=report["provenance"],
        mode=report["config"]["mode"],
        n_tasks=len(selected),
        archive_errors=errors,
        summary=totals,
        audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        interpretation=(
            "Archive integrity, exact support and independent saved-draw summaries; "
            "no refitting or claim of posterior mixing."
        ),
    )
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
