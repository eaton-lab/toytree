"""Prespecified flower examples and observed-assay extraction for Cookbooks."""

import json
from pathlib import Path

from toytree.pcm.examples.flower_pigments import simulate_flower_pigments

MANIFEST = json.loads(Path(__file__).with_name("manifest.json").read_text())


def flower_example(name="shared_step"):
    example = simulate_flower_pigments(**MANIFEST["examples"][name])
    flower = example.rna.query("tissue == 'flower'")
    rna = flower[["species", "plant"]].rename(columns={"plant": "sample"}).copy()
    # These offsets are declared simulation units, not estimated from responses.
    rna["TF"] = flower.tf_candidate.to_numpy() - 5
    chem = (
        example.chemistry[["species", "plant", "log_anthocyanin", "log_carotenoid"]]
        .rename(
            columns={"plant": "sample", "log_anthocyanin": "A", "log_carotenoid": "C"}
        )
        .copy()
    )
    chem[["A", "C"]] -= [1.5, 1.2]
    observations = {"RNA": rna, "chemistry": chem}
    assay_spec = {
        "RNA": {"traits": ["TF"], "pooling": 0.35},
        "chemistry": {
            "traits": ["A", "C"],
            "covariance": "correlated",
            "pooling": 0.35,
        },
    }
    means = (
        rna.groupby("species")[["TF"]]
        .mean()
        .join(chem.groupby("species")[["A", "C"]].mean())
    )
    return example, observations, assay_spec, means


def clade_folds(tree, max_size=6):
    """Topology-only partition into maximal clades no larger than max_size."""
    result = {}

    def visit(node):
        if len(node.get_leaves()) <= max_size:
            for name in node.get_leaf_names():
                result[name] = f"clade_{node.idx}"
        else:
            for child in node.children:
                visit(child)

    visit(tree.treenode)
    return result
