"""Probe rare-base compositions and strongly unequal exchangeabilities."""

import json
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

rows = []
for family in ("F81", "HKY85", "GTR"):
    for rare in (1e-4, 1e-6, 1e-9):
        try:
            opts = dict(base_frequencies=[rare, 0.2, 0.3, 0.5 - rare])
            if family == "HKY85":
                opts["kappa"] = 1000
            if family == "GTR":
                opts["exchangeabilities"] = [0.001, 1000, 0.1, 2, 10, 1]
            model = toytree.infer.NucleotideModel(family, **opts)
            tree = toytree.tree("((a:.1,b:.2):.3,c:.1,d:.2);")
            alignment = toytree.Alignment.from_string(
                ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-"
            )
            cache = EdgeLikelihoodCache(tree, alignment, model, backend="numba")
            reference = EdgeLikelihoodCache(tree, alignment, model, backend="numpy")
            worst = legacy_error = 0.0
            for local in cache.neighborhoods():
                complete = LocalNNI(
                    reference, local.u, local.v, local.clades, local.order
                )
                base = -local.evaluate(local.start, False)[0] / cache.nsites
                probe = LocalProbeCache(local, local.start, base)
                for index in range(5):
                    for length in (0.0, 1e-12, 1e-6, 0.1, 1.0, 10.0):
                        x = local.start.copy()
                        x[index] = length
                        actual = probe.objective(x)
                        expected = -local.evaluate(x, False)[0] / cache.nsites
                        numpy_value = -complete.evaluate(x, False)[0] / cache.nsites
                        legacy_error = max(legacy_error, abs(expected - numpy_value))
                        worst = max(worst, abs(actual - expected))
                        np.testing.assert_allclose(actual, expected, atol=2e-10, rtol=0)
            row = dict(
                family=family,
                rare=rare,
                max_error=worst,
                legacy_numpy_error=legacy_error,
                status="passed",
            )
        except Exception as exc:
            row = dict(family=family, rare=rare, status="error", error=str(exc))
        rows.append(row)
        print(row, flush=True)
Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
