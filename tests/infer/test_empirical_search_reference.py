"""Frozen empirical likelihood comparisons; ordinary tests do not require R."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree

BASE = Path(__file__).resolve().parents[2] / "validation/empirical_search"


@pytest.mark.parametrize("dataset", ["woodmouse", "yeast", "laurasiatherian"])
def test_empirical_external_likelihood(dataset):
    """Match phangorn on its saved tree, frequencies and exchangeabilities."""
    row = (
        pd.read_csv(BASE / "search_reference.tsv", sep="\t")
        .set_index("dataset")
        .loc[dataset]
    )
    alignment = toytree.io.read_alignment(BASE / f"{dataset}.fasta", format="fasta")
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=row[list("ACGT")].to_numpy(float),
        exchangeabilities=row[["AC", "AG", "AT", "CG", "CT", "GT"]].to_numpy(float),
    )
    observed = toytree.infer.sequence_tree_loglikelihood(
        toytree.tree(row.tree), alignment, model=model
    )
    assert observed == pytest.approx(row.log_likelihood, abs=1e-7, rel=0)


def test_saved_toytree_endpoints_match_external_evaluation():
    """Rescore all empirical endpoints against independent fixed-tree references."""
    reference = pd.read_csv(BASE / "fixed_reference.tsv", sep="\t").set_index("id")
    paths = list((BASE / "runs").glob("*.json"))
    assert len(paths) == 11
    expected_ids = {
        "-".join(row["case"])
        for row in (json.loads(path.read_text()) for path in paths)
        if row["status"] == "returned"
    }
    assert set(reference.index) == expected_ids
    for path in paths:
        row = json.loads(path.read_text())
        if row["status"] != "returned":
            continue
        alignment = toytree.io.read_alignment(
            BASE / f'{row["case"][0]}.fasta', format="fasta"
        )
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row["frequencies"],
            exchangeabilities=row["exchangeabilities"],
        )
        tree = toytree.tree(row["tree"])
        score = toytree.infer.sequence_tree_loglikelihood(tree, alignment, model=model)
        expected = float(reference.loc["-".join(row["case"]), "log_likelihood"])
        np.testing.assert_allclose([score, row["score"]], expected, atol=1e-7, rtol=0)
        assert set(tree.get_tip_labels()) == set(alignment.names)


def test_summary_preserves_incomplete_and_failed_cases():
    """Keep failures visible and do not infer completion from a high score."""
    from validation.empirical_search.summarize import summarize

    tree = toytree.tree("((a:1,b:1):1,c:1,d:1);")
    base = dict(
        case=["sample", "distance", "large"],
        status="returned",
        seconds=1,
        score=-10,
        tree=tree.write(),
        complete=False,
        stop="max_refits",
        proposals=5,
        full_refits=4,
        neighborhood_verified=False,
        joint_neighborhood_verified=False,
        exchangeabilities=[1, 2, 1, 1, 2, 1],
        frequencies=[0.25] * 4,
        non_acgt_fraction=0,
    )
    completed = dict(
        base,
        case=["sample", "71", "large"],
        score=-11,
        complete=True,
        stop="coordinate_stall",
    )
    timeout = dict(case=["sample", "73", "large"], status="timeout", seconds=300)
    rows = summarize([base, completed, timeout])
    assert rows[0]["gap_to_best"] == 0 and not rows[0]["complete"]
    assert rows[1]["gap_to_best"] == 1 and rows[1]["complete"]
    assert rows[2]["status"] == "timeout" and "score" not in rows[2]
