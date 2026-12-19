"""Regenerate median timing and whole-process memory tables from raw runs."""

import json
from pathlib import Path
from statistics import median


def summarize():
    """Write all completed and unfinished benchmark cases without hiding failures."""
    root = Path(__file__).parent
    rows = json.loads((root / "results.json").read_text())
    cases = list(dict.fromkeys(json.dumps(row["case"], sort_keys=True) for row in rows))
    stages = {
        name: idx
        for idx, name in enumerate(
            [
                "nj",
                "bionj",
                "upgma",
                "encoding",
                "distance",
                "fit",
                "diagnostics",
                "bootstrap",
                "workflow",
                "likelihood_fit",
            ]
        )
    }
    cases.sort(
        key=lambda key: (
            stages[json.loads(key)["stage"]],
            json.loads(key)["n"],
            json.loads(key).get("sites", 0),
            json.loads(key).get("shape", ""),
        )
    )
    lines = [
        "# Benchmark measurements",
        "",
        "Medians of three fresh-process runs; seconds exclude setup/imports, "
        "whereas peak MiB includes them. Missing repetitions and failures are "
        "reported explicitly. Ratios below one favor the optimized version.",
        "",
        "| Case | Baseline seconds | Optimized seconds | Time ratio | "
        "Baseline MiB | Optimized MiB | Memory ratio |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    incomplete = []
    for key in cases:
        case = json.loads(key)
        groups = [
            [
                row
                for row in rows
                if row["case"] == case and row["implementation"] == impl
            ]
            for impl in ["baseline", "optimized"]
        ]
        title = ", ".join(f"{k}={v}" for k, v in case.items())
        if any(
            len(group) != 3 or any("seconds" not in row for row in group)
            for group in groups
        ):
            incomplete.append((title, groups))
            continue
        times = [median(row["seconds"] for row in group) for group in groups]
        memory = [
            median(row["peak_bytes"] for row in group) / 2**20 for group in groups
        ]
        lines.append(
            f"| {title} | {times[0]:.6f} | {times[1]:.6f} | {times[1]/times[0]:.3f} "
            f"| {memory[0]:.1f} | {memory[1]:.1f} | {memory[1]/memory[0]:.3f} |"
        )
    if incomplete:
        lines += ["", "## Incomplete or failed cases", ""]
        for title, groups in incomplete:
            lines.append(f"- {title}")
            for impl, group in zip(["baseline", "optimized"], groups):
                for row in group:
                    if "seconds" not in row:
                        lines.append(
                            f"  - {impl} repetition {row['repeat']}: "
                            f"{row.get('error', 'five-minute timeout')}"
                        )
                if len(group) < 3:
                    lines.append(f"  - {impl}: {len(group)} of 3 repetitions recorded.")
    (root / "measurements.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    summarize()
