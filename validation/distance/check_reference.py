"""Compare the saved ape fixture with ToyTree; regenerate via compare_ape.R."""

from pathlib import Path

import numpy as np

import toytree


def check():
    """Check the saved matrix and tree distances against ape output."""
    lines = Path(__file__).with_name("ape-reference.tsv").read_text().splitlines()
    a = toytree.tree("((a:1,b:2):3,(c:4,d:5):6);")
    b = toytree.tree("((a:1,c:4):4,(b:2,d:5):7);")
    matrix = [[float(v) for v in row.split("\t")[1:]] for row in lines[2:6]]
    np.testing.assert_allclose(
        a.distance.get_tip_distance_matrix(df=True).loc[list("abcd"), list("abcd")],
        matrix,
    )
    assert a.distance.get_treedist_rf(b) == float(lines[6].split("\t")[1])
    np.testing.assert_allclose(
        a.distance.get_treedist_kf_branch_score(b),
        float(lines[7].split("\t")[1]),
        rtol=1e-12,
    )
    return {
        "ape": lines[0].split("\t")[1],
        "tip_matrix": "passed",
        "rf": "passed",
        "branch_score_equal_terminal_lengths": "passed",
    }


if __name__ == "__main__":
    print(check())
