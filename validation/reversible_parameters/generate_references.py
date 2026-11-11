"""Generate versioned phangorn fits; ordinary tests consume saved fixtures."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

import toytree

root = Path(__file__).parent
tree = toytree.tree("(((a:.1,b:.15):.08,c:.2):.12,d:.25,(e:.12,f:.18):.1);")
model = toytree.infer.NucleotideModel(
    "GTR",
    base_frequencies=[0.32, 0.18, 0.22, 0.28],
    exchangeabilities=[1, 4, 1.5, 0.5, 2, 0.8],
)
mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
data = tree.pcm.simulate_sequence_alignment(
    5000, model=model, rate_mixture=mixture, seed=31, return_type="alignment"
)
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    pd.DataFrame(data.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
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
    fits = pd.read_csv(path / "fits.csv")
    fits["alpha"] = fits["alpha"].astype(object).where(fits["alpha"].notna(), None)
    result = dict(
        versions=(path / "versions.txt").read_text().splitlines(),
        tree=tree.write(),
        alignment=data.to_dict(),
        fits=fits.to_dict("records"),
    )
(root / "references.json").write_text(json.dumps(result, indent=2) + "\n")
