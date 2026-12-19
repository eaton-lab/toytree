"""Compare fully verified single- and two-start fits on noisy simulated inputs."""

import json
import os
import warnings
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood import sequence_tree
from validation.joint_schedule.first_verified import joint_fit
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
original = sequence_tree.joint_fit
rows = []
try:
    for seed in range(6):
        tree = toytree.rtree.unittree(20, seed=seed).unroot()
        rng = np.random.default_rng(seed)
        for node in tree:
            node._dist *= 0.15 * rng.uniform(0.2, 2)
        tree._update()
        family = "HKY85" if seed % 2 == 0 else "GTR"
        params = dict(base_frequencies=[0.45, 0.1, 0.15, 0.3])
        params.update(
            dict(kappa=8)
            if family == "HKY85"
            else dict(exchangeabilities=[1, 8, 0.4, 2, 5, 1])
        )
        truth_model = toytree.infer.NucleotideModel(family, **params)
        mix = (
            None if seed % 3 == 0 else toytree.infer.SiteRateMixture.discrete_gamma(0.5)
        )
        alignment = tree.pcm.simulate_sequence_alignment(
            300, model=truth_model, rate_mixture=mix, seed=seed, return_type="alignment"
        )
        start = toytree.infer.infer_distance_tree(alignment)
        initial_model = toytree.infer.NucleotideModel(
            family,
            base_frequencies=[0.3, 0.2, 0.2, 0.3],
            **({"exchangeabilities": [1] * 6} if family == "GTR" else {}),
        )
        for mode in ("reference", "first"):
            sequence_tree.joint_fit = original if mode == "reference" else joint_fit
            try:
                with warnings.catch_warnings(record=True) as caught:
                    result = toytree.infer.fit_sequence_tree(
                        start,
                        alignment,
                        model=initial_model,
                        rate_mixture=mix,
                        fit_parameters=(
                            "kappa" if family == "HKY85" else "exchangeabilities",
                            "base_frequencies",
                        ),
                        full=True,
                    )
                fitted = result["tree"]
                model = result["fitted_model"]
                context = _SequencePruning(fitted, alignment, model, "likelihood", mix)
                score = (
                    context.evaluate(np.array([n.dist for n in fitted]))[0]
                    @ context.counts
                )
                np.testing.assert_allclose(
                    score, result["log_likelihood"], rtol=0, atol=1e-7
                )
                assert fitted.get_topology_id() == start.get_topology_id()
                row = dict(
                    seed=seed,
                    model=family,
                    mode=mode,
                    score=score,
                    solver=result["solver"],
                    warnings=[str(w.message) for w in caught],
                )
            except toytree.utils.ToytreeError as exc:
                row = dict(seed=seed, model=family, mode=mode, error=str(exc))
            rows.append(row)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2, default=str) + "\n"
            )
            print(seed, mode, row.get("score", row.get("error")), flush=True)
finally:
    sequence_tree.joint_fit = original
