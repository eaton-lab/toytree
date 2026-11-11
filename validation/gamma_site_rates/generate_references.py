"""Regenerate versioned phangorn gamma quadrature and fit references."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

import toytree

root = Path(__file__).parent
tree = toytree.tree("((a:.15,b:.25):.15,c:.3,d:.2);")
mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.5)
alignment = tree.pcm.simulate_sequence_alignment(
    3000, rate_mixture=mixture, seed=12, return_type="alignment"
)
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    pd.DataFrame(alignment.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
        path / "alignment.csv", index=False
    )
    subprocess.run(
        [
            "Rscript",
            str(root / "reference.R"),
            str(path / "alignment.csv"),
            str(path / "rates.csv"),
            str(path / "fit.csv"),
            str(path / "versions.txt"),
        ],
        check=True,
    )
    result = dict(
        versions=(path / "versions.txt").read_text().splitlines(),
        tree=tree.write(),
        alignment=alignment.to_dict(),
        rates=pd.read_csv(path / "rates.csv").to_dict("records"),
        fit=pd.read_csv(path / "fit.csv").iloc[0].to_dict(),
    )
(root / "references.json").write_text(json.dumps(result, indent=2) + "\n")
