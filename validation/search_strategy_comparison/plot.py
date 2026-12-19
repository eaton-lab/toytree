"""Plot paired likelihood differences without presenting repetitions as new data."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).parent
summary = json.loads((BASE / "summary.json").read_text())
fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
positions = {6: 0, 30: 1, 60: 2, 100: 3}
colors = {"bionj": "#24738a", "random": "#bb6837"}
markers = {"short_internal": "o", "unequal_gamma": "^"}
for row, budget in enumerate(("work", "elapsed")):
    for col, other in enumerate(("fixed", "single")):
        ax = axes[row, col]
        data = summary["comparisons"][budget + "-adaptive-vs-" + other]
        for entry in data["details"]:
            n, scenario, seed, start = entry["case"]
            offset = (-0.12 if start == "bionj" else 0.12) + (
                -0.035 if scenario == "short_internal" else 0.035
            )
            ax.scatter(
                positions[n] + offset,
                entry["difference"],
                c=colors[start],
                marker=markers[scenario],
                s=42,
                alpha=0.9,
                edgecolors="white",
                linewidths=0.4,
            )
        ax.axhline(0, color="#555555", linewidth=0.8)
        ax.set_title(f"{budget.capitalize()} limits: adaptive − {other}")
        ax.set_yscale("symlog", linthresh=1)
        ax.set_xticks(list(positions.values()), list(positions))
        ax.set_xlabel("Taxa")
        ax.set_ylabel("Δ log likelihood (symmetric log scale)")
        ax.grid(axis="y", alpha=0.15)
        ax.spines[["top", "right"]].set_visible(False)
        count = data["counts"]
        ax.text(
            0.02,
            0.97,
            f"W/T/L: {count.get('win',0)}/{count.get('tie',0)}/{count.get('loss',0)}"
            f"; missing pairs: {count.get('missing_pair', 0)}",
            transform=ax.transAxes,
            va="top",
            fontsize=9,
        )
handles = [
    plt.Line2D([], [], marker="o", color="none", markerfacecolor=c, label=start.title())
    for start, c in colors.items()
]
handles += [
    plt.Line2D(
        [], [], marker=m, color="#555555", linestyle="none", label=s.replace("_", " ")
    )
    for s, m in markers.items()
]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False)
fig.suptitle(
    "Higher points favor adaptive allocation; lower points favor its comparator",
    fontsize=12,
)
fig.tight_layout(rect=(0, 0.055, 1, 0.96))
fig.savefig(BASE / "paired-likelihood.png", dpi=160)
fig.savefig(BASE / "paired-likelihood.svg")
