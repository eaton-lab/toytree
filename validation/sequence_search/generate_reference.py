"""Enumerate all five-tip topologies and independently fit them using phangorn."""

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
import toytree

base = Path(__file__).parent
truth = toytree.tree("((a:.1,b:.15):.12,(c:.12,d:.15):.13,e:.2);")
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
alignment = truth.pcm.simulate_sequence_alignment(
    1500, model=model, seed=37, return_type="alignment"
)
trees = {truth.get_topology_id(): truth}
queue = [truth]
for tree in queue:
    for neighbor in toytree.mod.iter_nni_n(tree, n=1, order="sorted"):
        key = neighbor.get_topology_id()
        if key not in trees:
            trees[key] = neighbor
            queue.append(neighbor)
assert len(queue) == 15
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    pd.DataFrame(alignment.to_dict().items(), columns=["taxon", "sequence"]).to_csv(
        p / "data.csv", index=False
    )
    (p / "trees.nwk").write_text("\n".join(t.write() for t in queue))
    subprocess.run(
        [
            "Rscript",
            str(base / "reference.R"),
            str(p / "data.csv"),
            str(p / "trees.nwk"),
            str(p / "fits.csv"),
            str(p / "versions.txt"),
        ],
        check=True,
    )
    result = dict(
        truth=truth.write(),
        alignment=alignment.to_dict(),
        inputs=[t.write() for t in queue],
        versions=(p / "versions.txt").read_text().splitlines(),
        fits=pd.read_csv(p / "fits.csv").to_dict("records"),
    )
(base / "reference.json").write_text(json.dumps(result, indent=2) + "\n")
print("Saved", len(queue), "independent topology fits.")
