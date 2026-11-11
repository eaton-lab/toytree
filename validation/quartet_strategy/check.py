"""Rescore timed empirical endpoints with the frozen NumPy implementation."""

import hashlib
import importlib.metadata
import json
import platform
import statistics
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
rows = json.loads((base / "production.json").read_text())
rrows = pd.read_csv(base / "phangorn.tsv", sep="\t")
summary = []
for name in ("woodmouse", "laurasiatherian"):
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
    subset = [r for r in rows if r["case"][0] == name]
    expected = subset[0]
    starts = pd.read_csv(
        "validation/compiled_likelihood/results/reference-inputs.tsv", sep="\t"
    )
    rstart = toytree.tree(starts.loc[starts.dataset == name, "start_tree"].iloc[0])
    tstart = toytree.tree(expected["start_tree"])
    assert rstart.get_topology_id() == tstart.get_topology_id()
    names = sorted(alignment.names)
    rd = rstart.distance.get_tip_distance_matrix(df=True).loc[names, names]
    td = tstart.distance.get_tip_distance_matrix(df=True).loc[names, names]
    np.testing.assert_allclose(rd, td, rtol=0, atol=1e-12)
    for row in subset:
        assert row["status"] == "returned" and not row["errors"]
        for key in (
            "topology_id",
            "stop",
            "proposals",
            "full_refits",
            "complete",
            "neighborhood_verified",
            "joint_neighborhood_verified",
        ):
            assert row[key] == expected[key], key
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row["frequencies"],
            exchangeabilities=row["exchangeabilities"],
        )
        tree = toytree.tree(row["tree"])
        context = _SequencePruning(tree, alignment, model, "likelihood")
        score = context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        np.testing.assert_allclose(score, row["score"], rtol=0, atol=1e-7)
        np.testing.assert_allclose(score, expected["score"], rtol=0, atol=1e-7)
    for _, row in rrows[rrows.dataset == name].iterrows():
        model = toytree.infer.NucleotideModel(
            "GTR",
            base_frequencies=row[["A", "C", "G", "T"]].to_numpy(float),
            exchangeabilities=row[["AC", "AG", "AT", "CG", "CT", "GT"]].to_numpy(float),
        )
        tree = toytree.tree(row.tree)
        assert tree.get_topology_id() == expected["topology_id"]
        context = _SequencePruning(tree, alignment, model, "likelihood")
        score = context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        np.testing.assert_allclose(score, row.score, rtol=0, atol=1e-7)
    medians = {
        mode: statistics.median(r["api_seconds"] for r in subset if r["mode"] == mode)
        for mode in ("checked", "screen")
    }
    phangorn = statistics.median(rrows[rrows.dataset == name].seconds)
    summary.append(
        dict(
            dataset=name,
            **medians,
            phangorn=phangorn,
            speedup=medians["checked"] / medians["screen"],
            remaining_ratio=medians["screen"] / phangorn,
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
versions = {
    p: importlib.metadata.version(p) for p in ("numpy", "scipy", "numba", "pandas")
}
sources = [
    *base.glob("*.py"),
    *Path("toytree/infer/src").glob("_sequence_quartet*.py"),
    Path("toytree/infer/src/search/_sequence_nni.py"),
    Path("toytree/infer/src/search/sequence_search.py"),
]
env = dict(
    python=platform.python_version(),
    platform=platform.platform(),
    versions=versions,
    threads=1,
    sources={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
)
(base / "environment.json").write_text(json.dumps(env, indent=2) + "\n")
print(json.dumps(summary, indent=2))

# Simulated searches: reconstruct observations and independently rescore both paths.
scaling = json.loads((base / "scaling.json").read_text())
scaling_summary = []
for ntips, seed, gamma in [(30, 11, False), (30, 19, True), (100, 11, False)]:
    truth = toytree.rtree.unittree(ntips, seed=seed).unroot()
    for node in truth:
        node._dist *= 0.2
    truth._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7) if gamma else None
    alignment = truth.pcm.simulate_sequence_alignment(
        1000, model=model, rate_mixture=mixture, seed=seed, return_type="alignment"
    )
    subset = [r for r in scaling if r["ntips"] == ntips and r["seed"] == seed]
    assert len(subset) == 6
    for row in subset:
        assert not row["errors"] and row["rf_to_truth"] == 0
        assert row["topology"] == subset[0]["topology"]
        np.testing.assert_allclose(row["score"], subset[0]["score"], rtol=0, atol=1e-7)
        tree = toytree.tree(row["tree"])
        context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
        score = context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
        np.testing.assert_allclose(score, row["score"], rtol=0, atol=1e-7)
    scaling_summary.append(
        dict(
            ntips=ntips,
            seed=seed,
            gamma=gamma,
            **{
                mode: statistics.median(
                    r["seconds"] for r in subset if r["mode"] == mode
                )
                for mode in ("checked", "screen")
            },
        )
    )
(base / "scaling-summary.json").write_text(json.dumps(scaling_summary, indent=2) + "\n")
quality = json.loads((base / "quality.json").read_text())
assert len(quality) == 302
assert all(r["status"] == "ok" and not r["missed_improvement"] for r in quality)
print(
    "Verified 12 empirical ToyTree, 6 R, 18 simulated endpoints "
    "and 302 candidate decisions."
)
