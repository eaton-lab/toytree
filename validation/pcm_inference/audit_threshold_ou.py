"""Inspect saved OU threshold studies without generating data or refitting.

This audit keeps failed diagnostic checks in every denominator. It separates
initial calibration, sensitivity fits, the selected longer runs, and cost-only
scaling fits. Cache hashes identify the exact evidence used by the report.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, chisquare

from validation.pcm_inference.threshold_ou_study import score, write_json


def finite_extreme(rows, name, function):
    """Leave undefined diagnostics undefined rather than making them favorable."""
    values = [r.get(name) for r in rows if r.get(name) is not None]
    values = [v for v in values if np.isfinite(v)]
    return float(function(values)) if values else None


def variant(task):
    """Distinguish selected extensions from unselected prior-generative fits."""
    return (
        "extended"
        if task.get("extended")
        else "sensitivity"
        if task.get("sensitivity")
        else "initial"
    )


def audit(cache, output):
    """Score complete saved evidence and verify deterministic extension prefixes."""
    cache, output = Path(cache), Path(output)
    manifest = json.loads((cache / "manifest.json").read_text())
    tasks = manifest["tasks"]
    if len({t["id"] for t in tasks}) != len(tasks):
        raise ValueError("Duplicate task identities in manifest.")
    records, hashes, rows, missing, sensitivity, extensions = {}, {}, [], [], [], []
    means = {}
    for task in tasks:
        path = cache / Path(task["path"]).name
        if not path.exists():
            missing.append(task["id"])
            continue
        record = json.loads(path.read_text())
        if record["task"] != task or record["id"] != task["id"]:
            raise ValueError(f"Task configuration differs: {path}")
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        records[task["id"]] = record
        summary = [r for r in record.get("summary", []) if not r.get("fixed")]
        parameters = [
            r for r in summary if not r.get("quantity", "").startswith("liability[")
        ]
        probabilities = [
            r for r in record.get("probability_diagnostics", []) if not r.get("fixed")
        ]
        rows.append(
            dict(
                id=task["id"],
                model=task["model"],
                category=task["category"],
                variant=variant(task),
                complete=record.get("complete", False) and "error" not in record,
                converged=record.get("converged", False) and "error" not in record,
                error=record.get("error"),
                root_model=record.get("details", {}).get("root_model"),
                nstates=record.get("details", {}).get("nstates"),
                shape=record.get("details", {}).get("shape"),
                regime_design=record.get("details", {}).get("regime_design"),
                max_rhat=finite_extreme(summary, "rhat", max),
                min_bulk_ess=finite_extreme(summary, "ess_bulk", min),
                min_tail_ess=finite_extreme(summary, "ess_tail", min),
                max_parameter_rhat=finite_extreme(parameters, "rhat", max),
                max_probability_mcse=finite_extreme(probabilities, "mcse_mean", max),
                probability_checks=len(probabilities),
                probability_checks_not_passed=sum(
                    r.get("status") != "passed" for r in probabilities
                ),
                seconds=record.get("seconds"),
                worker_peak_rss_mib=record.get("worker_peak_rss_mib"),
            )
        )
        if not record.get("complete") or "error" in record:
            continue
        archive = path.with_suffix(".npz")
        hashes[archive.name] = hashlib.sha256(archive.read_bytes()).hexdigest()
        with np.load(archive) as arrays:
            expected = (4, task["nsteps"] - task["burnin"])
            if any(
                v.shape != expected or not np.isfinite(v).all() for v in arrays.values()
            ):
                raise ValueError(f"Invalid retained parameter array: {archive}")
            units = record["details"]["units"]
            means[task["id"]] = {}
            for name, values in arrays.items():
                if name == "alpha":
                    values = values * units
                elif name.startswith("log_gap["):
                    values = values - np.log(units) / 2
                else:
                    values = values / np.sqrt(units)
                means[task["id"]][name] = dict(
                    mean=float(values.mean()), sd=float(values.std(ddof=1))
                )

    # The scorer supplies normalized errors and coverage from every complete fit.
    # Its temporary output is a report artifact, never a fit cache mutation.
    scored = score(
        manifest, output.with_name(output.stem + "-metrics.json"), cache=cache
    )
    for group in scored["groups"]:
        covered = int(round(group["coverage90"] * group["n"]))
        interval = binomtest(covered, group["n"]).proportion_ci(confidence_level=0.95)
        group["coverage90_binomial95"] = [interval.low, interval.high]
        if group["calibration_eligible"]:
            # A descriptive coarse rank check; correlated quantities are never
            # pooled as independent replicates or selected by diagnostic outcome.
            result = chisquare(group["rank_counts"])
            group["rank_uniform_chisquare"] = float(result.statistic)
            group["rank_uniform_pvalue"] = float(result.pvalue)

    for task in tasks:
        identity = task["id"]
        if task.get("sensitivity") and identity in means:
            original = identity.removesuffix("-prior")
            if original in means:
                for name, item in means[identity].items():
                    reference = means[original][name]
                    difference = item["mean"] - reference["mean"]
                    sensitivity.append(
                        dict(
                            id=identity,
                            model=task["model"],
                            quantity=name,
                            normalized_mean_change=difference,
                            change_in_initial_posterior_sd=(
                                difference / reference["sd"]
                                if reference["sd"]
                                else None
                            ),
                        )
                    )
        if task.get("extended") and identity in means:
            original = identity.removesuffix("-extended")
            if original not in records:
                raise ValueError(f"Missing original fit for {identity}")
            with (
                np.load(cache / (identity + ".npz")) as longer,
                np.load(cache / (original + ".npz")) as shorter,
            ):
                exact = set(longer.files) == set(shorter.files) and all(
                    np.array_equal(
                        longer[name][:, : shorter[name].shape[1]], shorter[name]
                    )
                    for name in shorter.files
                )
            if not exact:
                raise ValueError(f"Extension changed original draws: {identity}")
            extensions.append(
                dict(
                    id=identity,
                    exact_original_draws=True,
                    original_converged=records[original]["converged"],
                    extended_converged=records[identity]["converged"],
                )
            )

    panels = []
    for key in sorted({(r["model"], r["category"], r["variant"]) for r in rows}):
        selected = [r for r in rows if (r["model"], r["category"], r["variant"]) == key]
        panels.append(
            dict(
                zip(["model", "category", "variant"], key),
                n=len(selected),
                complete=sum(r["complete"] for r in selected),
                converged=sum(r["converged"] for r in selected),
                fits_with_probability_checks_not_passed=sum(
                    r["probability_checks_not_passed"] > 0 for r in selected
                ),
                max_rhat=finite_extreme(selected, "max_rhat", max),
                min_bulk_ess=finite_extreme(selected, "min_bulk_ess", min),
                max_probability_mcse=finite_extreme(
                    selected, "max_probability_mcse", max
                ),
                median_seconds=finite_extreme(selected, "seconds", np.median),
            )
        )
    report = dict(
        tasks_expected=len(tasks),
        missing=missing,
        panels=panels,
        source=manifest["source"]["sha256"],
        audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        input_sha256=hashes,
        runs=rows,
        metrics=scored["groups"],
        prior_sensitivity=sensitivity,
        extensions=extensions,
        notes=[
            "Initial SBC groups alone are calibration-eligible; "
            "all mixing failures remain included.",
            "Coverage intervals are exact binomial 95% intervals "
            "across independently generated datasets.",
            "Rank p-values are descriptive, unadjusted, and based on "
            "one retained draw per independent chain.",
            "Scaling runs use short chains to measure cost, "
            "not to establish large-tree convergence.",
            "RSS is the worker process high-water mark, "
            "not an isolated per-task memory estimate.",
            "All runtime measurements include concurrent local load.",
        ],
    )
    write_json(output, report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.cache, args.output)
    print(
        f"Audited {len(result['runs'])}/{result['tasks_expected']} saved fits; "
        f"{len(result['extensions'])} exact extensions."
    )
