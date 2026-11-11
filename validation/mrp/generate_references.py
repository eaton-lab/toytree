"""Generate phangorn fixtures without using ToyTree's encoder or scorer."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
# Hand-written incomplete binary characters, including repeats, complements,
# constants, entirely unknown characters, and conflicts.
MATRIX = [
    [0, 0, 0, 1, 0, -1],
    [0, 1, 0, 1, 0, -1],
    [1, 0, -1, 0, 0, -1],
    [1, 1, 1, 0, 0, -1],
    [-1, 1, 1, -1, 0, -1],
    [-1, -1, 0, -1, 0, -1],
]


def run():
    """Save 105 independent topologies and character scores."""
    labels = list("abcdef")
    with tempfile.TemporaryDirectory() as temp:
        temp = Path(temp)
        pd.DataFrame(MATRIX, index=labels).replace(-1, "?").to_csv(temp / "data.csv")
        version = subprocess.check_output(
            [
                "Rscript",
                str(HERE / "reference.R"),
                str(temp / "data.csv"),
                str(temp / "trees.nwk"),
                str(temp / "scores.csv"),
            ],
            text=True,
        )
        result = dict(
            phangorn_version=version.strip(),
            labels=labels,
            matrix=MATRIX,
            trees=(temp / "trees.nwk").read_text().splitlines(),
            scores=pd.read_csv(temp / "scores.csv")["score"].tolist(),
        )
    (HERE / "references.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    run()
