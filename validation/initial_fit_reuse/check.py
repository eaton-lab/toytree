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
rows = json.loads((base / "final.json").read_text())
rrows = pd.read_csv(Path("validation/adaptive_pruning_scale/phangorn.tsv"), sep="\t")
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
            "proposals",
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
        for mode in ("reference", "compiled")
    }
    phangorn = statistics.median(rrows[rrows.dataset == name].seconds)
    summary.append(
        dict(
            dataset=name,
            **medians,
            phangorn=phangorn,
            speedup=medians["reference"] / medians["compiled"],
            remaining_ratio=medians["compiled"] / phangorn,
        )
    )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))


scaling = json.loads((base / "final-scaling.json").read_text())
scaling_summary = []
for dataset in ("taxa30", "taxa100"):
    subset = [r for r in scaling if r["dataset"] == dataset]
    assert len(subset) == 6
    for row in subset:
        np.testing.assert_allclose(row["score"], subset[0]["score"], atol=1e-7, rtol=0)
        assert row["topology"] == subset[0]["topology"]
        assert row["complete"] and not row["errors"]
        assert row["full_refits"] == (6 if row["mode"] == "reference" else 4)
    scaling_summary.append(
        dict(
            dataset=dataset,
            **{
                mode: statistics.median(
                    r["seconds"] for r in subset if r["mode"] == mode
                )
                for mode in ("reference", "reuse")
            },
        )
    )
(base / "scaling-summary.json").write_text(json.dumps(scaling_summary, indent=2) + "\n")
for dataset in ("woodmouse", "laurasiatherian"):
    subset = [r for r in rows if r["case"][0] == dataset]
    ref = next(r for r in subset if r["mode"] == "reference")
    for row in subset:
        assert row["full_refits"] == ref["full_refits"] - 2 * (
            row["mode"] == "compiled"
        )
print(
    "Verified 20 new and 6 previously measured R endpoints; "
    "checked 12 independently rescored scaling endpoints."
)

source_paths = list(base.glob("*.py")) + [
    Path("toytree/infer/src/search/sequence_joint_search.py"),
    Path("tests/infer/test_initial_fit_reuse.py"),
    Path("toytree/infer/src/search/sequence_search.py"),
    Path("tests/infer/test_sequence_joint_search.py"),
    Path("tests/infer/test_verified_fit_reuse.py"),
    Path("validation/search_strategy_comparison/study.py"),
]
metadata = {
    "python": platform.python_version(),
    "platform": platform.platform(),
    "versions": {
        name: importlib.metadata.version(name)
        for name in ("numpy", "scipy", "numba", "pandas")
    },
    "threads": 1,
    "sources": {
        str(path): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in source_paths
    },
}
(base / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")
