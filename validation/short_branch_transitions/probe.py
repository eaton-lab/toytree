"""Compare current and cancellation-resistant transitions with SciPy expm."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from toytree.infer import NucleotideModel
from toytree.infer.src.search._sequence_nni_backend import compiled_transitions
from validation.inference_cleanup.import_snapshot import load_snapshot
original = load_snapshot('validation.short_branch_transitions.reference_numba').checked_transitions

rows = []
for family in ("F81", "HKY85", "GTR"):
    for rare in (1e-4, 1e-6, 1e-9):
        options = {"base_frequencies": [rare, 0.2, 0.3, 0.5 - rare]}
        if family == "HKY85":
            options["kappa"] = 1000
        if family == "GTR":
            options["exchangeabilities"] = [0.001, 1000, 0.1, 2, 10, 1]
        model = NucleotideModel(family, **options)
        for length in (1e-16, 1e-12, 1e-8, 1e-4, 0.1, 10.0):
            reference = expm(model.q_matrix * length)
            vectors = model._eigenvectors
            stable = np.eye(4) + (
                (vectors * np.expm1(model._eigenvalues * length)) @ vectors.T
            ) * np.sqrt(model._pi[None, :] / model._pi[:, None])
            compiled = compiled_transitions(model, [length], [1.0])[0, 0]
            current = model.transition_matrix(length)
            previous = original(
                np.array([length]),
                np.ones(1),
                model._eigenvalues,
                model._eigenvectors,
                model._pi,
            )[0][0, 0]
            mask = ~np.eye(4, dtype=bool)
            result = {"family": family, "rare": rare, "length": length}
            for name, matrix in [
                ("original_compiled", previous),
                ("current", current),
                ("compiled", compiled),
                ("expm1", stable),
            ]:
                result[name] = {
                    "absolute_error": float(np.max(np.abs(matrix - reference))),
                    "offdiagonal_relative_error": float(
                        np.max(np.abs(matrix[mask] / reference[mask] - 1))
                    ),
                    "minimum": float(matrix.min()),
                }
            rows.append(result)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
for name in ("current", "compiled", "expm1"):
    short = [r for r in rows if r["length"] <= 1e-8]
    print(
        name,
        "worst short relative error:",
        max(r[name]["offdiagonal_relative_error"] for r in short),
    )
