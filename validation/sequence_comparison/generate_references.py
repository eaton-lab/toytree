"""Save independent phangorn modelTest comparisons for ordinary R-free tests."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

import toytree

base = Path(__file__).parent
tree = toytree.tree("((a:.1,b:.15):.08,c:.2,d:.18);")
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
data = tree.pcm.simulate_sequence_alignment(
    2000,
    model=model,
    rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    seed=35,
    return_type="alignment",
)
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    pd.DataFrame(data.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
        p / "data.csv", index=False
    )
    subprocess.run(
        [
            "Rscript",
            str(base / "reference.R"),
            str(p / "data.csv"),
            str(p / "reference.csv"),
            str(p / "versions.txt"),
        ],
        check=True,
    )
    fits = pd.read_csv(p / "reference.csv")
    result = dict(
        tree=tree.write(),
        alignment=data.to_dict(),
        versions=(p / "versions.txt").read_text().splitlines(),
        fits=fits.to_dict("records"),
    )
(base / "references.json").write_text(json.dumps(result, indent=2) + "\n")
print(fits.to_string(index=False))
