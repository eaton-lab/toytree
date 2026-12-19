"""Warm transition construction timings, including repeated and zero lengths."""

import json
import timeit
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions, transitions
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

model = toytree.infer.NucleotideModel("HKY85", base_frequencies=[0.1, 0.2, 0.3, 0.4])
rows = []
for n in [5, 200, 1000]:
    for pattern in ["distinct", "zero", "repeated"]:
        lengths = (
            np.linspace(0.001, 0.5, n)
            if pattern == "distinct"
            else np.zeros(n)
            if pattern == "zero"
            else np.full(n, 0.1)
        )
        rates = np.array([0.0, 0.5, 1.0, 2.0])
        compiled_transitions(model, lengths, rates)
        row = dict(edges=n, pattern=pattern)
        for name, method in [("numpy", transitions), ("numba", compiled_transitions)]:
            row[name] = timeit.repeat(
                lambda: method(model, lengths, rates), number=100, repeat=3
            )
        rows.append(row)
        rooted_lengths = np.r_[lengths, 0.0]
        context = SimpleNamespace(model=model)
        row["full_numpy_unique"] = timeit.repeat(
            lambda: _SequencePruning._transitions(context, rooted_lengths),
            number=100,
            repeat=3,
        )
        row["full_numba"] = timeit.repeat(
            lambda: compiled_transitions(model, lengths, np.ones(1)),
            number=100,
            repeat=3,
        )
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
