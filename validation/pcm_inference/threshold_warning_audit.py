"""Audit saved OU warnings without refitting or reclassifying convergence.

Run with ``python -m validation.pcm_inference.threshold_warning_audit``.
Compact summaries identify flagged quantities, not the draw-level cause of a
constant estimate. Original reports are immutable inputs to this audit.
"""

import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def audit():
    """Separate coordinate failures from probability-only warnings."""
    panels = {}
    for panel in ("confirmation", "extensions"):
        path = ROOT / f"results-threshold-root-{panel}.json"
        report = json.loads(path.read_text())
        fits = report["fits"]
        rows = []
        for fit in fits:
            if fit["converged"] and fit["probabilities_passed"]:
                continue
            roots = [
                r
                for r in fit["root_conditional"]
                if r["status"] not in ("passed", "fixed")
            ]
            rows.append(
                dict(
                    id=fit["id"],
                    coordinate_passed=fit["converged"],
                    all_node_probability_flags=fit["probability_check_failures"],
                    root_flags=[
                        {
                            key: row[key]
                            for key in (
                                "state",
                                "status",
                                "mean",
                                "mcse_mean",
                                "rhat",
                                "ess_mean",
                            )
                        }
                        for row in roots
                    ],
                    nonroot_flags=fit["probability_check_failures"] - len(roots),
                )
            )
        panels[panel] = dict(
            input=path.name,
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            totals=report["totals"],
            coordinate_failures=[f["id"] for f in fits if not f["converged"]],
            probability_only_failures=[
                f["id"]
                for f in fits
                if f["converged"] and not f["probabilities_passed"]
            ],
            flagged_root_status_counts=dict(
                Counter(r["status"] for row in rows for r in row["root_flags"])
            ),
            flagged_fits=rows,
        )
    return dict(
        panels=panels,
        limitations=[
            "This is an audit of saved summaries, not a new fit or draw-level replay.",
            (
                "Constant conditional zeros may reflect empty feasible intervals, "
                "floating-point underflow, or unexplored posterior regions; "
                "summaries cannot distinguish these."
            ),
            (
                "A conditional zero at every retained draw does not prove a "
                "posterior category impossible."
            ),
            (
                "A check_mixing flag with acceptable aggregate R-hat/ESS may reflect "
                "a constant individual chain; chain draws are required to diagnose it."
            ),
        ],
        decision=(
            "Retain all original flags and thresholds. Test numerical interval "
            "masses independently before changing production calculations."
        ),
    )


if __name__ == "__main__":
    target = ROOT / "results-threshold-warning-audit.json"
    target.write_text(json.dumps(audit(), indent=2, allow_nan=False) + "\n")
    print(target)
