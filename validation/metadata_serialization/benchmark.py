"""Reproducible metadata I/O timings; run from the repository with PYTHONPATH=."""

import argparse
import hashlib
import json
import platform
import shlex
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import toytree


def make_tree(size, annotated):
    """Build the same seeded plain or annotated tree for every stage."""
    tree = toytree.rtree.unittree(size, seed=123)
    if annotated:
        tree = tree.set_node_data(
            "rate",
            {n.idx: 0.01 + n.idx * 1e-7 for n in tree},
            metadata={"association": "edge", "notes": {"source": "benchmark"}},
        )
        tree = tree.set_node_data("group", {n.idx: str(n.idx % 4) for n in tree})
        tree = tree.set_node_data(
            "posterior",
            {
                n.idx: [0.05 + (n.idx % 100) * 0.001, 0.15, 0.8 - (n.idx % 100) * 0.001]
                for n in tree
            },
            metadata={"state_labels": ["A", "B", "C"], "type": "probabilities"},
        )
    return tree


def measure(function, reps):
    """Warm up once and report all timed repetitions and their median."""
    function()  # warmup
    samples = []
    for _ in range(reps):
        start = time.perf_counter()
        value = function()
        samples.append(time.perf_counter() - start)
    return {"median": statistics.median(samples), "samples": samples}, value


def main():
    """Measure I/O and optional CLI pipelines, checking deterministic output."""
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--stage", required=True)
    parser.add_argument("--sizes", type=int, nargs="+", default=[1000, 10000])
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--pipeline", action="store_true")
    args = parser.parse_args()
    assert args.reps > 0
    report = {
        "stage": args.stage,
        "python": sys.version,
        "platform": platform.platform(),
        "rows": [],
    }
    for size in args.sizes:
        for annotated in (False, True):
            tree = make_tree(size, annotated)
            features = sorted(set(tree.features) - {"idx", "height"})

            def write():
                return tree.write(features=features, include_metadata=True)

            writing, text = measure(write, args.reps)
            reading, restored = measure(lambda: toytree.tree(text), args.reps)
            # Outside timed regions: unchanged bytes after a public parse/write,
            # and a digest for comparing output between optimization stages.
            assert restored.write(features=features, include_metadata=True) == text
            row = {
                "tips": size,
                "annotated": annotated,
                "bytes": len(text.encode()),
                "sha256": hashlib.sha256(text.encode()).hexdigest(),
                "write": writing,
                "read": reading,
            }
            if args.pipeline and annotated and size == max(args.sizes):
                with tempfile.TemporaryDirectory() as directory:
                    source = Path(directory) / "input.nwk"
                    source.write_text(text)
                    cli = [sys.executable, "-m", "toytree.cli.main"]
                    commands = [
                        cli + ["root", "outgroup", "-i", str(source), "-n", "r0"],
                        cli + ["root", "outgroup", "-n", "r1"],
                        cli + ["root", "unroot"],
                    ]

                    def pipeline():
                        result = subprocess.run(
                            [
                                "bash",
                                "-o",
                                "pipefail",
                                "-c",
                                " | ".join(shlex.join(cmd) for cmd in commands),
                            ],
                            capture_output=True,
                            check=True,
                        )
                        assert not result.stderr, result.stderr
                        return result.stdout

                    row["pipeline"], output = measure(pipeline, args.reps)
                    row["pipeline_sha256"] = hashlib.sha256(output).hexdigest()
                    expected = tree.root("r0").root("r1").unroot()
                    assert toytree.tree(output.decode()).write(
                        features=features, include_metadata=True
                    ) == expected.write(features=features, include_metadata=True)
            report["rows"].append(row)
            print(json.dumps(row), flush=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
