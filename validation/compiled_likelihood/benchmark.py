"""Run with `python -m validation.compiled_likelihood.benchmark` (single thread).

Each timed search runs in a fresh subprocess with a five-minute limit. Three
warmed repetitions and cold/JIT warmup costs are retained separately.
"""

import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

import numba
import numpy as np
import scipy

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.empirical_search.study import run

from .adapters import backend

BASE = Path(__file__).resolve().parent
DATA = BASE.parent / "empirical_search"


def kernels(dataset):
    """Measure warmed identical evaluation batches for every experimental mode."""
    alignment = toytree.io.read_alignment(DATA / f"{dataset}.fasta")
    tree = toytree.infer.infer_distance_tree(alignment)
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    context = _SequencePruning(tree, alignment, model, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    local = next(EdgeLikelihoodCache(tree, alignment, model).neighborhoods())
    rows = []
    for mode in ("reference", "batch", "pruning", "local", "combined"):
        with backend(mode):
            begin = time.perf_counter()
            context.evaluate(lengths, True)
            local.evaluate(local.start)
            warmup = time.perf_counter() - begin
            for component, callback in (
                ("pruning", lambda: context.evaluate(lengths, True)),
                ("nni", lambda: local.evaluate(local.start)),
            ):
                timings = []
                for _ in range(3):
                    begin = time.perf_counter()
                    for _ in range(100):
                        callback()
                    timings.append((time.perf_counter() - begin) / 100)
                rows.append(
                    dict(
                        dataset=dataset,
                        mode=mode,
                        component=component,
                        patterns=len(context.counts),
                        warmup_seconds=warmup,
                        seconds=timings,
                        median_seconds=float(np.median(timings)),
                    )
                )
    return rows


def worker(mode, case):
    # Initialize both compiled dispatchers before timing any search, including
    # the reference process, so peak RSS is not an implementation comparison.
    """Warm dispatchers and time a single search in an isolated process."""
    warmup = time.perf_counter()
    alignment = toytree.io.read_alignment(DATA / "woodmouse.fasta")
    tree = toytree.infer.infer_distance_tree(alignment)
    context = _SequencePruning(tree, alignment, None, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    local = next(EdgeLikelihoodCache(tree, alignment).neighborhoods())
    with backend("combined"):
        context.evaluate(lengths, True)
        local.evaluate(local.start)
    warmup = time.perf_counter() - warmup
    before = os.getloadavg()
    with backend(mode):
        row = run(case)
    row.update(
        mode=mode,
        warmup_seconds=warmup,
        load_before=before,
        load_after=os.getloadavg(),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return row


def main():
    """Save reproducible timings and explicit timeout or failure outcomes."""
    if len(sys.argv) > 1:
        print(json.dumps(worker(sys.argv[1], json.loads(sys.argv[2]))))
        return
    output = BASE / "results"
    output.mkdir(exist_ok=True)
    environment = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        numba=numba.__version__,
        cpu=platform.processor(),
        load=os.getloadavg(),
        source_hashes={
            str(p): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [
                BASE / "kernels.py",
                BASE / "adapters.py",
                Path("toytree/infer/src/likelihood/sequence_tree.py"),
                Path("toytree/infer/src/search/_sequence_nni.py"),
            ]
        },
        threads={
            k: os.environ.get(k)
            for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
    )
    (output / "environment.json").write_text(json.dumps(environment, indent=2))
    rows = kernels("woodmouse") + kernels("laurasiatherian")
    (output / "kernels.json").write_text(json.dumps(rows, indent=2))
    for case in (
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ):
        for rep in range(3):
            for mode in ("reference", "batch", "combined"):
                path = output / f"{'-'.join(case)}-{mode}-{rep}.json"
                if path.exists():
                    continue
                try:
                    proc = subprocess.run(
                        [
                            sys.executable,
                            "-m",
                            "validation.compiled_likelihood.benchmark",
                            mode,
                            json.dumps(case),
                        ],
                        capture_output=True,
                        text=True,
                        timeout=300,
                        check=True,
                    )
                    row = json.loads(proc.stdout)
                except subprocess.TimeoutExpired:
                    row = dict(
                        status="timeout", limit_seconds=300, mode=mode, case=case
                    )
                except subprocess.CalledProcessError as exc:
                    row = dict(
                        status="process_error", stderr=exc.stderr, mode=mode, case=case
                    )
                path.write_text(json.dumps(row, indent=2))
                print(path.name, row.get("seconds"), row.get("stop"), flush=True)


if __name__ == "__main__":
    main()
