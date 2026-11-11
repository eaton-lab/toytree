"""Quick fixed-coordinate differential timing before full-search acceptance."""

import json
import os
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.inference_cleanup.import_snapshot import load_snapshot
Reference = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

rows = []
for dataset in ["woodmouse", "laurasiatherian"]:
    alignment = toytree.io.read_alignment(
        f"validation/empirical_search/{dataset}.fasta", format="fasta"
    )
    tree = toytree.infer.infer_distance_tree(alignment)
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
    )
    lengths = np.array([n.dist for n in tree])
    for mixture in [None, toytree.infer.SiteRateMixture.discrete_gamma(0.7)]:
        for derivatives in [None, coordinates.derivatives(coordinates.starts)]:
            ref = Reference(tree, alignment, model, "likelihood", mixture)
            os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
            new = _SequencePruning(tree, alignment, model, "likelihood", mixture)
            a, ag = ref.evaluate(lengths, True, derivatives)
            b, bg = new.evaluate(lengths, True, derivatives)
            np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)
            np.testing.assert_allclose(ag, bg, atol=1e-7, rtol=1e-6)
            if derivatives is not None:
                np.testing.assert_allclose(
                    ref.model_scores, new.model_scores, atol=1e-7, rtol=1e-6
                )
            times = []
            for ctx in [ref, new]:
                start = time.perf_counter()
                for _ in range(100):
                    ctx.evaluate(lengths, True, derivatives)
                times.append(time.perf_counter() - start)
            row = dict(
                dataset=dataset,
                mixture=mixture is not None,
                model_gradient=derivatives is not None,
                before=times[0],
                after=times[1],
            )
            rows.append(row)
            print(row, flush=True)
Path("validation/pruning_workspace/pilot.json").write_text(
    json.dumps(rows, indent=2) + "\n"
)
