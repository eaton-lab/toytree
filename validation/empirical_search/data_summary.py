"""Describe actual saved data, including byte-safe observation counts."""

import json
from pathlib import Path

import numpy as np

import toytree

BASE = Path(__file__).resolve().parent
stats = {}
for path in BASE.glob("*.fasta"):
    alignment = toytree.io.read_alignment(path, format="fasta")
    data = alignment.to_numpy().astype("U1")
    symbols, counts = np.unique(data, return_counts=True)
    distances = toytree.infer.sequence_distance_matrix(alignment, model="p")
    pairs = distances.to_numpy()[np.triu_indices(alignment.nseqs, 1)]
    stats[path.stem] = dict(
        nseqs=alignment.nseqs,
        nsites=alignment.nsites,
        non_acgt_fraction=float(np.mean(~np.isin(data, list("ACGT")))),
        symbols=dict(zip(symbols.tolist(), counts.tolist())),
        mean_pairwise_p=float(pairs.mean()),
        max_pairwise_p=float(pairs.max()),
    )
(BASE / "data_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
