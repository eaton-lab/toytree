"""Regenerate versioned independent reference fixtures (requires R/ape)."""

import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.hierarchy import cophenet, linkage
from scipy.spatial.distance import squareform

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(531)
cases = []
for index in range(12):
    raw = rng.uniform(0.1, 10, (7, 7))
    matrix = (raw + raw.T) / 2
    np.fill_diagonal(matrix, 0)
    labels = list("abcdefg")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pd.DataFrame(matrix, index=labels, columns=labels).to_csv(tmp / "matrix.csv")
        version = subprocess.check_output(
            [
                "Rscript",
                str(HERE / "reference.R"),
                str(tmp / "matrix.csv"),
                str(tmp / "nj.nwk"),
                str(tmp / "bionj.nwk"),
            ],
            text=True,
        )
        cases.append(
            dict(
                matrix=matrix.tolist(),
                labels=labels,
                nj=(tmp / "nj.nwk").read_text().strip(),
                bionj=(tmp / "bionj.nwk").read_text().strip(),
                upgma_distances=squareform(
                    cophenet(linkage(squareform(matrix), method="average"))
                ).tolist(),
            )
        )
(HERE / "references.json").write_text(
    json.dumps(
        dict(
            ape_version=version.strip(),
            scipy_version=scipy.__version__,
            seed=531,
            cases=cases,
        ),
        indent=2,
    )
    + "\n"
)
