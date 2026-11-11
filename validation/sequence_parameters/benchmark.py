"""Single-threaded, isolated reference/current pruning and fixed-fit timings."""

import argparse
import importlib.util
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import toytree
from toytree.pcm import simulate_sequence_alignment
from toytree.infer import NucleotideModel


def reference(filename="reference_sequence_tree.py"):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._reference_sequence_tree", path
    )
    module = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, module)
    return module


def run(n, sites, patterns, version):
    from toytree.infer.src.likelihood import sequence_tree

    module = (
        reference()
        if version == "reference"
        else reference("initial_optimized_sequence_tree.py")
        if version == "initial"
        else sequence_tree
    )
    tree = toytree.rtree.baltree(n, treeheight=0.3, seed=42)
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    alignment = simulate_sequence_alignment(
        tree,
        nsites=sites if patterns == "varied" else 50,
        model=model,
        seed=42,
        return_type="alignment",
    )
    if patterns == "repeated":
        alignment = alignment.select_sites(np.arange(sites) % 50)
    context = module._SequencePruning(tree, alignment, model, "likelihood")
    lengths = np.array([node.dist for node in tree])
    context.evaluate(lengths, gradient=True)
    kernel = []
    for _ in range(3):
        start = time.perf_counter()
        for _ in range(10):
            context.evaluate(lengths, gradient=True)
        kernel.append((time.perf_counter() - start) / 10)
    start = time.perf_counter()
    fitted = module.fit_sequence_tree(tree, alignment, model=model, full=True)
    elapsed = time.perf_counter() - start
    return dict(
        n=n,
        sites=sites,
        patterns=patterns,
        version=version,
        kernel_seconds=kernel,
        fit_seconds=elapsed,
        log_likelihood=fitted["log_likelihood"],
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        numpy=np.__version__,
        python=sys.version,
        threads=os.environ.get("OPENBLAS_NUM_THREADS"),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", nargs=4)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.case:
        n, sites, patterns, version = args.case
        print(json.dumps(run(int(n), int(sites), patterns, version)))
    else:
        output = Path(__file__).with_name("benchmark.jsonl")
        done = set()
        if args.resume and output.exists():
            for line in output.read_text().splitlines():
                row = json.loads(line)
                done.add(
                    (
                        row["n"],
                        row["sites"],
                        row["patterns"],
                        row["version"],
                        row["repetition"],
                    )
                )
        with output.open("a" if args.resume else "w") as handle:
            for n in (30, 100):
                for sites in (500, 5000):
                    for patterns in ("repeated", "varied"):
                        for version in ("reference", "initial"):
                            # Warm up a separate process, followed by three fresh measurements.
                            for rep in range(-1, 3):
                                if (n, sites, patterns, version, rep) in done:
                                    continue
                                cmd = [
                                    sys.executable,
                                    __file__,
                                    "--case",
                                    str(n),
                                    str(sites),
                                    patterns,
                                    version,
                                ]
                                try:
                                    result = subprocess.run(
                                        cmd,
                                        capture_output=True,
                                        text=True,
                                        timeout=300,
                                        check=True,
                                    )
                                    row = json.loads(result.stdout)
                                    row["repetition"] = rep
                                except (
                                    subprocess.TimeoutExpired,
                                    subprocess.CalledProcessError,
                                ) as exc:
                                    row = dict(
                                        n=n,
                                        sites=sites,
                                        patterns=patterns,
                                        version=version,
                                        repetition=rep,
                                        unfinished=True,
                                        error=str(exc),
                                    )
                                handle.write(json.dumps(row) + "\n")
                                handle.flush()
