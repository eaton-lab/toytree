"""Short noisy alignments test trajectory changes beyond exact-topology examples."""

import json
import os
import warnings
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
rows = []
for seed in range(6):
    truth = toytree.rtree.unittree(30, seed=seed).unroot()
    rng = np.random.default_rng(seed)
    for node in truth:
        node._dist *= 0.25 * rng.uniform(0.3, 2.0)
    truth._update()
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=[0.3, 0.2, 0.15, 0.35],
        exchangeabilities=[1, 3, 2, 0.7, 4, 1],
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.7)
    alignment = truth.pcm.simulate_sequence_alignment(
        300, model=model, rate_mixture=mix, seed=seed, return_type="alignment"
    )
    start = toytree.infer.infer_distance_tree(alignment)
    if any(
        len(n.children) > (3 if n.is_root() else 2) for n in start if not n.is_leaf()
    ):
        start = start.mod.resolve_polytomies(dist=0, seed=seed)
    original = start.write(dist_formatter="%.17g")
    for mode in ("off", "compatible"):
        os.environ["TOYTREE_NNI_BATCHING"] = mode
        with warnings.catch_warnings(record=True) as caught:
            result = toytree.infer.search_sequence_tree(
                start,
                alignment,
                model=model,
                rate_mixture=mix,
                max_evaluations=1000,
                max_refits=100,
                max_rounds=10,
                full=True,
            )
        tree = result["tree"]
        context = _SequencePruning(tree, alignment, model, "likelihood", mix)
        score = context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        np.testing.assert_allclose(score, result["log_likelihood"], rtol=0, atol=1e-7)
        assert start.write(dist_formatter="%.17g") == original
        rows.append(
            dict(
                seed=seed,
                mode=mode,
                score=score,
                rf_to_truth=tree.distance.get_treedist_rf(truth),
                tree=tree.write(dist_formatter="%.17g"),
                topology=tree.get_topology_id(),
                stop=result["stop_reason"],
                errors=result["errors"],
                proposals=result["proposals"],
                full_refits=result["full_refits"],
                accepted_moves=result["accepted_moves"],
                batched_moves=int((result["history"].status == "accepted_batch").sum()),
                warnings=[str(w.message) for w in caught],
            )
        )
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(rows, indent=2) + "\n"
        )
        print(
            seed,
            mode,
            score,
            rows[-1]["rf_to_truth"],
            result["stop_reason"],
            flush=True,
        )
