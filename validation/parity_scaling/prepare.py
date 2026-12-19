"""Save matched simulated alignments and starting topologies outside timers."""

import json
from pathlib import Path

import numpy as np

import toytree

base = Path(__file__).parent
rows = []
for size in (30, 100):
    tree = toytree.rtree.unittree(size, seed=17).unroot()
    rng = np.random.default_rng(18)
    for node in tree:
        node._dist = 0.0 if node.is_root() else float(rng.uniform(0.01, 0.06))
    tree._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.15, 0.35]
    )
    aln = tree.pcm.simulate_sequence_alignment(
        1000, model=model, seed=24, return_type="alignment"
    )
    start = tree.mod.move_nni_n(n=3, mode="walk", seed=73)
    stem = f"taxa{size}"
    (base / f"{stem}.fasta").write_text(aln.write(format="fasta"))
    rows.append(
        dict(
            dataset=stem,
            taxa=size,
            sites=1000,
            truth=tree.write(dist_formatter="%.17g", internal_labels=None),
            start=start.write(dist_formatter="%.17g", internal_labels=None),
            start_rf=start.distance.get_treedist_rf(tree),
        )
    )
(base / "inputs.json").write_text(json.dumps(rows, indent=2) + "\n")
