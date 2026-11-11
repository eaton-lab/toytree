"""Regenerate phangorn fixtures; ordinary tests use the saved JSON."""

import json
from pathlib import Path
import subprocess
import tempfile
import pandas as pd
import toytree
from toytree.infer import NucleotideModel
from toytree.pcm import simulate_sequence_alignment

root = Path(__file__).parent
model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
alignment = simulate_sequence_alignment(
    tree, nsites=2000, model=model, seed=98, return_type="alignment"
)
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory)
    pd.DataFrame(alignment.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
        path / "alignment.csv", index=False
    )
    subprocess.run(
        [
            "Rscript",
            str(root / "reference.R"),
            str(path / "alignment.csv"),
            str(path / "fits.csv"),
            str(path / "versions.txt"),
        ],
        check=True,
    )
    result = dict(
        versions=(path / "versions.txt").read_text().splitlines(),
        alignment=alignment.to_dict(),
        tree=tree.write(),
        fits=pd.read_csv(path / "fits.csv").to_dict("records"),
    )
(root / "references.json").write_text(json.dumps(result, indent=2) + "\n")
