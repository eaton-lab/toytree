"""Independently rescore saved RAxML-NG trees and parameters using Toytree."""

import json
from pathlib import Path
import re

import toytree


def main():
    directory = Path(__file__).resolve().parent
    results = json.loads((directory / "results.json").read_text())
    for row in results["runs"]:
        if not row["mode"].startswith("raxml"):
            continue
        rates = re.search(r"HKY\{([^}]+)\}", row["model"]).group(1)
        rates = [float(x) for x in rates.split("/")]
        frequencies = re.search(r"\+FU\{([^}]+)\}", row["model"]).group(1)
        frequencies = [float(x) for x in frequencies.split("/")]
        # bestModel prints six decimals; renormalize the rounded frequencies.
        frequencies = [x / sum(frequencies) for x in frequencies]
        model = toytree.infer.NucleotideModel(
            "HKY85", kappa=rates[1] / rates[0], base_frequencies=frequencies
        )
        score = toytree.infer.sequence_tree_loglikelihood(
            toytree.tree(row["tree"]),
            toytree.io.read_alignment(directory / f"hky-{row['ntips']}.fasta"),
            model=model,
        )
        row["independent_likelihood"] = score
        row["independent_likelihood_difference"] = score - row["likelihood"]
    results["max_raxml_rescore_difference"] = max(
        abs(row["independent_likelihood_difference"])
        for row in results["runs"]
        if row["mode"].startswith("raxml")
    )
    (directory / "results.json").write_text(json.dumps(results, indent=2))
    print(
        "Max RAxML/Toytree rescore difference:", results["max_raxml_rescore_difference"]
    )


if __name__ == "__main__":
    main()
