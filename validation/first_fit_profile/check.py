"""Rescore experimental endpoints using the frozen NumPy implementation."""

import hashlib
import importlib.metadata
import json
import platform
import statistics
from pathlib import Path

import numpy as np

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

base = Path(__file__).parent
summary = []
for filename in ("production.json", "derivative.json", "allocating-derivative.json"):
    rows = json.loads((base / filename).read_text())
    for name in ("woodmouse", "laurasiatherian"):
        alignment = toytree.io.read_alignment(
            f"validation/empirical_search/{name}.fasta"
        )
        subset = [r for r in rows if r["case"][0] == name]
        assert len(subset) == 10
        expected = subset[0]
        for row in subset:
            assert row["status"] == "returned" and not row["errors"]
            for key in (
                "proposals",
                "full_refits",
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
            score = (
                context.evaluate(np.array([n.dist for n in tree]))[0] @ context.counts
            )
            np.testing.assert_allclose(score, row["score"], rtol=0, atol=1e-7)
            np.testing.assert_allclose(score, expected["score"], rtol=0, atol=1e-7)
        times = {
            mode: statistics.median(
                r["api_seconds"] for r in subset if r["mode"] == mode
            )
            for mode in ("reference", "compiled")
        }
        summary.append(
            dict(
                experiment=filename,
                dataset=name,
                **times,
                ratio=times["compiled"] / times["reference"],
            )
        )
(base / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
metadata = dict(
    python=platform.python_version(),
    platform=platform.platform(),
    threads=1,
    versions={
        name: importlib.metadata.version(name)
        for name in ("numpy", "scipy", "numba", "pandas")
    },
    sources={
        str(path): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in base.glob("*.py")
    },
)
(base / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(summary, indent=2))
print("Independently verified all 60 experimental and reference endpoints.")
