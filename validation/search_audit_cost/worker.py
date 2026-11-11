"""Reproducible bounded empirical search study; run from the repository root."""

import time
import warnings
from pathlib import Path

import numpy as np

import toytree

BASE = Path("validation/empirical_search").resolve()
BUDGETS = {"small": (100, 30), "medium": (300, 100), "large": (1000, 300)}


def run(case, audit):
    """Run one independently budgeted start and verify its returned endpoint."""
    dataset, start_name, budget = case
    alignment = toytree.io.read_alignment(BASE / f"{dataset}.fasta", format="fasta")
    original = alignment.to_numpy()
    start = toytree.infer.infer_distance_tree(alignment)
    if any(
        len(n.children) > (3 if n.is_root() else 2) for n in start if not n.is_leaf()
    ):
        start = start.mod.resolve_polytomies(dist=0, seed=0)
    if start_name != "distance":
        start = start.mod.move_nni_n(n=3, mode="walk", seed=int(start_name))
    initial_newick = start.write(dist_formatter="%.17g", internal_labels=None)
    initial_id = start.get_topology_id()
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    proposals, refits = BUDGETS[budget]
    options = dict(
        max_evaluations=proposals,
        max_refits=refits,
        max_cycles=10,
        max_rounds=30,
        verify_neighbors=audit,
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
    )
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = toytree.infer.search_sequence_tree_joint(
                start, alignment, model=model, **options
            )
            tree = result["tree"]
            fitted = result["fitted_model"]
            rescored = toytree.infer.sequence_tree_loglikelihood(
                tree, alignment, model=fitted
            )
            np.testing.assert_allclose(
                rescored, result["log_likelihood"], rtol=0, atol=1e-7
            )
            assert set(tree.get_tip_labels()) == set(alignment.names)
            assert all(np.isfinite(n.dist) and n.dist >= 0 for n in tree)
            assert all(c.up is n for n in tree for c in n.children)
            row = dict(
                status="returned",
                score=result["log_likelihood"],
                rescored=rescored,
                tree=tree.write(dist_formatter="%.17g", internal_labels=None),
                topology_id=tree.get_topology_id(),
                frequencies=fitted.base_frequencies.tolist(),
                exchangeabilities=fitted.exchangeabilities.tolist(),
                complete=result["complete"],
                stop=result["stop_reason"],
                neighborhood_verified=result["neighborhood_verified"],
                joint_neighborhood_verified=result["joint_neighborhood_verified"],
                proposals=result["proposals"],
                full_refits=result["full_refits"],
                errors=result["errors"],
                history=result["history"].to_dict(orient="records"),
            )
        except Exception as exc:
            row = dict(status="error", error=type(exc).__name__ + ": " + str(exc))
    np.testing.assert_array_equal(alignment.to_numpy(), original)
    assert start.write(dist_formatter="%.17g", internal_labels=None) == initial_newick
    row.update(
        case=case,
        seconds=time.perf_counter() - begin,
        options=options,
        start_tree=initial_newick,
        start_topology_id=initial_id,
        warnings=[str(w.message) for w in caught],
        nseqs=alignment.nseqs,
        nsites=alignment.nsites,
        non_acgt_fraction=float(np.mean(~np.isin(original.astype("U1"), list("ACGT")))),
    )
    return row
