"""Independently re-evaluate saved endpoints with the frozen NumPy evaluator."""

import json
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).resolve().parent
checks = []
for path in sorted((base / "runs").glob("*.json")):
    row = json.loads(path.read_text())
    if row["status"] != "returned":
        checks.append(dict(file=path.name, status=row["status"]))
        continue
    case = row["case"]
    if case in ("woodmouse", "laurasiatherian"):
        alignment = toytree.io.read_alignment(
            f"validation/empirical_search/{case}.fasta", format="fasta"
        )
        mixture = None
    else:
        generating = toytree.rtree.unittree(30 if case == "gamma30" else 100, seed=4)
        for node in generating:
            node._dist *= 0.4
        generating._update()
        generator = toytree.infer.NucleotideModel(
            "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
        mixture = (
            toytree.infer.SiteRateMixture.discrete_gamma(0.7)
            if case == "gamma30"
            else None
        )
        alignment = generating.pcm.simulate_sequence_alignment(
            2000, model=generator, rate_mixture=mixture, seed=8, return_type="alignment"
        )
    model = toytree.infer.NucleotideModel(
        "GTR",
        base_frequencies=row["frequencies"],
        exchangeabilities=row["exchangeabilities"],
    )
    tree = toytree.tree(row["tree"])
    context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    score = float(
        context.counts @ context.evaluate(np.array([n.dist for n in tree]))[0]
    )
    np.testing.assert_allclose(score, row["score"], atol=1e-7, rtol=0)
    assert tree.get_topology_id() == row["topology_id"]
    checks.append(
        dict(
            file=path.name,
            status="verified",
            reference_score=score,
            difference=score - row["score"],
        )
    )
    if row["backend"] == "numba":
        before = json.loads(
            path.with_name(path.name.replace("-numba-", "-numpy-")).read_text()
        )
        assert before["status"] == "returned"
        assert before["topology_id"] == row["topology_id"]
        np.testing.assert_allclose(before["score"], row["score"], atol=1e-7, rtol=0)
        for key in (
            "stop",
            "complete",
            "proposals",
            "full_refits",
            "neighborhood_verified",
            "joint_neighborhood_verified",
        ):
            if key in before:
                assert before[key] == row[key], (case, key)
        # Compare patristic lengths independently of arbitrary rooting/ordering.
        first = toytree.tree(before["tree"])
        for a in alignment.names:
            for b in alignment.names:
                np.testing.assert_allclose(
                    first.distance.get_node_distance(a, b),
                    tree.distance.get_node_distance(a, b),
                    atol=1e-6,
                    rtol=1e-5,
                )
(base / "independent_checks.json").write_text(json.dumps(checks, indent=2) + "\n")
print(f"{len(checks)} result records checked")
