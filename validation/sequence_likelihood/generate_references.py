"""Regenerate versioned phangorn likelihood fixtures; tests need no R."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def run():
    """Fit identical fixed models using an independent two-tip likelihood."""
    alignment = {
        "a": "ACGT" * 12,
        "b": "GCGTACGA" + "ACGT" * 9 + "RCGN",
        "c": "ACAT" + "ACGT" * 8 + "TCGTACGTAC?T",
    }
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        pd.DataFrame(list(alignment.items()), columns=["taxon", "sequence"]).to_csv(
            path / "alignment.csv", index=False
        )
        subprocess.run(
            [
                "Rscript",
                str(HERE / "reference.R"),
                str(path / "alignment.csv"),
                str(path / "results.csv"),
                str(path / "versions.txt"),
            ],
            check=True,
        )
        versions = (path / "versions.txt").read_text().splitlines()
        result = dict(
            phangorn_version=versions[0],
            ape_version=versions[1],
            alignment=alignment,
            base_frequencies=[0.4, 0.1, 0.2, 0.3],
            cases=pd.read_csv(path / "results.csv").to_dict(orient="records"),
        )
        (HERE / "references.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    run()
