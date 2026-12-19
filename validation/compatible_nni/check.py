"""Independently rescore paired searches and fresh phangorn reference endpoints."""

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
starts = pd.read_csv(
    "validation/compiled_likelihood/results/reference-inputs.tsv", sep="\t"
)
summary = []
for name in ("woodmouse", "laurasiatherian"):
    alignment = toytree.io.read_alignment(f"validation/empirical_search/{name}.fasta")
    subset = [r for r in rows if r["case"][0] == name]
    assert len(subset) == 10
    expected = subset[0]
    rstart = toytree.tree(starts.loc[starts.dataset == name, "start_tree"].iloc[0])
    tstart = toytree.tree(expected["start_tree"])
    assert rstart.get_topology_id() == tstart.get_topology_id()
    names = sorted(alignment.names)
    np.testing.assert_allclose(
        rstart.distance.get_tip_distance_matrix(df=True).loc[names, names],
        tstart.distance.get_tip_distance_matrix(df=True).loc[names, names],
        rtol=0,
        atol=1e-12,
    )
    for row in subset:
        assert row["status"] == "returned" and not row["errors"]
        for key in (
            "topology_id",
            "stop",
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
        for mode in ("off", "compatible")
    }
    phangorn = statistics.median(rrows[rrows.dataset == name].seconds)
    summary.append(
        dict(
            dataset=name,
            **medians,
            phangorn=phangorn,
            speedup=medians["off"] / medians["compatible"],
            remaining_ratio=medians["compatible"] / phangorn,
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))

scaling = json.loads((base / "scaling.json").read_text())
scaling_summary = []
for ntips, seed, gamma in [
    (30, 11, False),
    (30, 19, True),
    (100, 11, False),
    (100, 23, False),
]:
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
        assert not row["errors"]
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
            rf_to_truth=subset[0]["rf_to_truth"],
            **{
                mode: statistics.median(
                    r["seconds"] for r in subset if r["mode"] == mode
                )
                for mode in ("off", "compatible")
            },
        )
    )
(base / "scaling-summary.json").write_text(json.dumps(scaling_summary, indent=2) + "\n")
versions = {
    p: importlib.metadata.version(p) for p in ("numpy", "scipy", "numba", "pandas")
}
sources = [
    *base.glob("*.py"),
    Path("toytree/infer/src/search/_nni_state.py"),
    Path("toytree/infer/src/search/_sequence_nni_batch.py"),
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
print("Verified 20 empirical ToyTree, 6 R, and 24 simulated endpoints.")

# The noisy study independently rescores every endpoint while generating it.
quality = json.loads((base / "quality.json").read_text())
assert len(quality) == 12
quality_summary = []
for seed in range(6):
    pair = {row["mode"]: row for row in quality if row["seed"] == seed}
    a, b = pair["off"], pair["compatible"]
    assert not a["errors"] and not b["errors"]
    assert a["topology"] == b["topology"] and a["rf_to_truth"] == b["rf_to_truth"]
    np.testing.assert_allclose(a["score"], b["score"], rtol=0, atol=1e-7)
    quality_summary.append(
        dict(
            seed=seed,
            delta_log_likelihood=b["score"] - a["score"],
            rf_off=a["rf_to_truth"],
            rf_batched=b["rf_to_truth"],
            batched_moves=b["batched_moves"],
        )
    )
(base / "quality-summary.json").write_text(json.dumps(quality_summary, indent=2) + "\n")
control = json.loads((base / "control.json").read_text())
reference = next(row for row in scaling if row["ntips"] == 100 and row["seed"] == 11)
for row in control:
    assert not row["errors"] and row["topology"] == reference["topology"]
    np.testing.assert_allclose(row["score"], reference["score"], rtol=0, atol=1e-7)
(base / "control-summary.json").write_text(
    json.dumps(
        {
            mode: statistics.median(
                row["seconds"] for row in control if row["mode"] == mode
            )
            for mode in ("off", "compatible")
        },
        indent=2,
    )
    + "\n"
)
