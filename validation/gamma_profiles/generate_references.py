"""Regenerate phangorn nuisance-refitted profile fixtures on shared input data."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

root = Path(__file__).parent
source = json.loads((root.parent / "gamma_site_rates/references.json").read_text())
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    pd.DataFrame(source["alignment"].items(), columns=["taxon", "sequence"]).to_csv(
        path / "data.csv", index=False
    )
    subprocess.run(
        [
            "Rscript",
            str(root / "reference.R"),
            str(path / "data.csv"),
            str(path / "fits.csv"),
            str(path / "versions.txt"),
        ],
        check=True,
    )
    result = dict(
        versions=(path / "versions.txt").read_text().splitlines(),
        alignment=source["alignment"],
        tree=source["tree"],
        profiles=pd.read_csv(path / "fits.csv").to_dict("records"),
    )
(root / "references.json").write_text(json.dumps(result, indent=2) + "\n")
