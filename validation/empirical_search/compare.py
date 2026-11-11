"""Export matched inputs or independently rescore phangorn's saved outputs."""

import json
import sys
from pathlib import Path

import pandas as pd

import toytree

BASE = Path(__file__).resolve().parent


def main():
    """Prepare external inputs or check matched likelihood results."""
    runs = [json.loads(p.read_text()) for p in sorted((BASE / "runs").glob("*.json"))]
    if len(sys.argv) > 1 and sys.argv[1] == "prepare":
        rows = []
        for run in runs:
            if run["status"] != "returned":
                continue
            d, s, b = run["case"]
            row = dict(
                id="-".join(run["case"]),
                dataset=d,
                start=s,
                budget=b,
                tree=run["tree"],
                start_tree=run["start_tree"],
            )
            row.update(zip("ACGT", run["frequencies"]))
            row.update(
                zip(("AC", "AG", "AT", "CG", "CT", "GT"), run["exchangeabilities"])
            )
            rows.append(row)
        pd.DataFrame(rows).to_csv(BASE / "reference_inputs.tsv", sep="\t", index=False)
        return
    fixed = pd.read_csv(BASE / "fixed_reference.tsv", sep="\t").set_index("id")
    rows = []
    for run in runs:
        if run["status"] != "returned":
            continue
        diff = run["rescored"] - float(
            fixed.loc["-".join(run["case"]), "log_likelihood"]
        )
        assert abs(diff) < 1e-7, diff
        rows.append(dict(case=run["case"], kind="fixed_tree", difference=diff))
    for _, r in pd.read_csv(BASE / "search_reference.tsv", sep="\t").iterrows():
        a = toytree.io.read_alignment(BASE / f"{r.dataset}.fasta", format="fasta")
        tree = toytree.tree(r.tree)
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=r[list("ACGT")].to_numpy(float),
            exchangeabilities=r[["AC", "AG", "AT", "CG", "CT", "GT"]].to_numpy(float),
        )
        score = toytree.infer.sequence_tree_loglikelihood(tree, a, model=model)
        assert abs(score - r.log_likelihood) < 1e-7
        matching = [
            x for x in runs if x["case"][0] == r.dataset and x["status"] == "returned"
        ]
        best = max(matching, key=lambda x: x["score"])
        rows.append(
            dict(
                dataset=r.dataset,
                kind="external_search",
                external_score=r.log_likelihood,
                rescored=score,
                best_toytree_score=best["score"],
                toytree_minus_external=best["score"] - r.log_likelihood,
                best_case=best["case"],
                normalized_rf=toytree.distance.get_treedist_rf(
                    tree, toytree.tree(best["tree"]), normalize=True
                ),
            )
        )
    (BASE / "comparison.json").write_text(json.dumps(rows, indent=2) + "\n")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
