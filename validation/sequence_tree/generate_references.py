"""Regenerate independently evaluated R fixtures; ordinary tests need no R."""

import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
# Deliberately independent four-tip simulator, with explicit analytical JC Q.
rng = np.random.default_rng(44)
q = np.full((4, 4), 1 / 3)
np.fill_diagonal(q, -1)
root = rng.integers(4, size=2000)


def evolve(state, t):
    """Draw descendant bases from independently exponentiated transition rows."""
    p = expm(q * t)
    return np.array([rng.choice(4, p=p[s]) for s in state])


internal = evolve(root, 0.15)
bases = np.array(list("ACGT"))
alignment = {
    name: "".join(bases[states])
    for name, states in [
        ("a", evolve(internal, 0.1)),
        ("b", evolve(internal, 0.2)),
        ("c", evolve(root, 0.3)),
        ("d", evolve(root, 0.2)),
    ]
}
# Include uncertain and unknown observations without changing column selection.
alignment["a"] = "RYN?" + alignment["a"][4:]
alignment["b"] = "AC-." + alignment["b"][4:]
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    pd.DataFrame(alignment.items(), columns=["taxon", "sequence"]).to_csv(
        tmp / "input.csv", index=False
    )
    subprocess.run(
        [
            "Rscript",
            str(HERE / "reference.R"),
            str(tmp / "input.csv"),
            str(tmp / "out.csv"),
            str(tmp / "versions.txt"),
        ],
        check=True,
    )
    versions = (tmp / "versions.txt").read_text().splitlines()
    output = dict(
        phangorn_version=versions[0],
        ape_version=versions[1],
        newick="((a:0.1,b:0.2):0.15,c:0.3,d:0.2);",
        alignment=alignment,
        evaluations=pd.read_csv(tmp / "out.csv").to_dict("records"),
    )
(HERE / "references.json").write_text(json.dumps(output, indent=2) + "\n")
