"""Freeze the primary parity panel; generation is outside inference timings."""

import hashlib
import json
from pathlib import Path

import numpy as np

import toytree

base = Path(__file__).parent / "inputs"
base.mkdir(exist_ok=True)
rows = []
for ntips in (100, 300, 500):
    for family in ("HKY85", "GTR"):
        for seed in (17, 29):
            tree = toytree.rtree.unittree(ntips, seed=seed).unroot()
            rng = np.random.default_rng(seed + 1)
            for node in tree:
                node._dist = 0.0 if node.is_root() else float(rng.uniform(0.01, 0.06))
            tree._update()
            kwargs = dict(base_frequencies=[0.3, 0.2, 0.15, 0.35])
            if family == "HKY85":
                kwargs["kappa"] = 3
            else:
                kwargs["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
            model = toytree.infer.NucleotideModel(family, **kwargs)
            mixture = (
                toytree.infer.SiteRateMixture.discrete_gamma(0.7)
                if family == "GTR"
                else None
            )
            alignment = tree.pcm.simulate_sequence_alignment(
                2000,
                model=model,
                rate_mixture=mixture,
                seed=seed + 7,
                return_type="alignment",
            )
            start = tree.mod.move_nni_n(n=3, mode="walk", seed=seed + 56)
            label = f"{family.lower()}-{ntips}-{seed}"
            path = base / (label + ".fasta")
            path.write_text(alignment.write(format="fasta"))
            rows.append(
                dict(
                    dataset=label,
                    taxa=ntips,
                    sites=2000,
                    seed=seed,
                    model=family,
                    generating_parameters=kwargs,
                    alpha=0.7 if mixture else None,
                    truth=tree.write(dist_formatter="%.17g", internal_labels=None),
                    start=start.write(dist_formatter="%.17g", internal_labels=None),
                    start_rf=start.distance.get_treedist_rf(tree),
                    fasta=str(path),
                    sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                )
            )
            (base / "manifest.json").write_text(json.dumps(rows, indent=2) + "\n")
            print(label, flush=True)
