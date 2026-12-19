"""Opt-in performance and exact-preservation checks for metadata text pipelines."""

import json
import os
import shlex
import statistics
import subprocess
import sys
import time

import pytest
from conftest import metadata_bytes

import toytree


@pytest.mark.skipif(
    os.environ.get("TOYTREE_RUN_PERF_TESTS") != "1",
    reason="set TOYTREE_RUN_PERF_TESTS=1 to run performance tests",
)
def test_metadata_pipeline_benchmark(tmp_path):
    """Report timings without hardware-specific speed assertions; require parity."""
    reps = int(os.environ.get("TOYTREE_PERF_REPS", "3"))
    sizes = [
        int(os.environ.get("TOYTREE_PERF_SMALL_TIPS", "100")),
        int(os.environ.get("TOYTREE_PERF_LARGE_TIPS", "500")),
    ]
    assert reps > 0 and all(size >= 2 for size in sizes)
    cli = [sys.executable, "-m", "toytree.cli.main"]
    rows = []
    for ntips in sizes:
        for annotated in [False, True]:
            tree = toytree.rtree.unittree(ntips, seed=123)
            if annotated:
                tree = tree.set_node_data(
                    "rate",
                    {n.idx: 0.01 + n.idx * 1e-7 for n in tree},
                    metadata={"association": "edge", "notes": {"source": "benchmark"}},
                )
                tree = tree.set_node_data(
                    "group", {n.idx: str(n.idx % 4) for n in tree}
                )
                tree = tree.set_node_data(
                    "posterior",
                    {
                        n.idx: [
                            0.05 + (n.idx % 100) * 0.001,
                            0.15,
                            0.8 - (n.idx % 100) * 0.001,
                        ]
                        for n in tree
                    },
                    metadata={
                        "state_labels": ["A", "B", "C"],
                        "type": "probabilities",
                    },
                )
            source = tmp_path / "input.nwk"
            tree.write(
                source,
                features=set(tree.features) - {"idx", "height"},
                include_metadata=True,
            )

            def run():
                commands = [
                    cli + ["root", "outgroup", "-i", str(source), "-n", "r0"],
                    cli + ["root", "outgroup", "-n", "r1"],
                    cli + ["root", "unroot"],
                ]
                start = time.perf_counter()
                result = subprocess.run(
                    [
                        "bash",
                        "-o",
                        "pipefail",
                        "-c",
                        " | ".join(shlex.join(c) for c in commands),
                    ],
                    capture_output=True,
                )
                elapsed = time.perf_counter() - start
                assert result.returncode == 0, result.stderr.decode()
                assert not result.stderr
                return elapsed, result.stdout

            # Compare with the same operations performed through Python.
            _, expected = run()
            reference = tree.root("r0").root("r1").unroot()
            assert expected == metadata_bytes(reference)
            row = {
                "tips": ntips,
                "annotated": annotated,
                "text_bytes": source.stat().st_size,
                "text_times": [],
            }
            for _ in range(reps):
                elapsed, output = run()
                assert output == expected
                row["text_times"].append(elapsed)
            row["text_median"] = statistics.median(row["text_times"])
            rows.append(row)
            print(json.dumps(row), flush=True)
    report = tmp_path / "transport-benchmark.json"
    report.write_text(json.dumps(rows, indent=2) + "\n")
    print(f"Benchmark report: {report}")
