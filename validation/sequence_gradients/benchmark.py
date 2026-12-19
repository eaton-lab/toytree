"""Fresh-process, single-thread reference/current fixed and joint fit benchmarks."""

import importlib.util
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy

import toytree
from toytree.infer import NucleotideModel
from toytree.infer.src.likelihood import sequence_tree
from toytree.pcm import simulate_sequence_alignment


def reference():
    """Load both frozen modules with package-relative imports."""
    helper_spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._gradient_reference_parameters",
        Path(__file__).with_name("reference_sequence_parameters.py"),
    )
    helper = importlib.util.module_from_spec(helper_spec)
    sys.modules[helper_spec.name] = helper
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(helper_spec, helper)
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._gradient_reference",
        Path(__file__).with_name("reference_sequence_tree.py"),
    )
    module = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, module)
    return module


def run(n, mode, version):
    """Time one complete fit without retaining extra likelihood contexts."""
    module = reference() if version == "reference" else sequence_tree
    tree = toytree.rtree.baltree(n, treeheight=0.3, seed=42)
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    alignment = simulate_sequence_alignment(
        tree, nsites=1000, model=model, seed=42, return_type="alignment"
    )
    start = time.perf_counter()
    fit = module.fit_sequence_tree(
        tree,
        alignment,
        model=model,
        full=True,
        fit_parameters=("kappa", "base_frequencies") if mode == "joint" else (),
    )
    return dict(
        taxa=n,
        sites=1000,
        mode=mode,
        version=version,
        seconds=time.perf_counter() - start,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        log_likelihood=fit["log_likelihood"],
        parameters=fit["parameters"]["fitted"].tolist(),
        evaluations=fit["solver"].get("total_likelihood_evaluations"),
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads=os.environ.get("OPENBLAS_NUM_THREADS"),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(run(int(sys.argv[1]), *sys.argv[2:])))
    else:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        output = Path(__file__).with_name("benchmark.jsonl")
        with output.open("w") as handle:
            for n in (30, 100):
                for mode in ("fixed", "joint"):
                    for repetition in range(4):
                        for version in ("reference", "current"):
                            try:
                                result = subprocess.run(
                                    [sys.executable, __file__, str(n), mode, version],
                                    env=env,
                                    text=True,
                                    capture_output=True,
                                    timeout=300,
                                    check=True,
                                )
                                row = json.loads(result.stdout)
                                row["warnings"] = result.stderr
                            except (
                                subprocess.TimeoutExpired,
                                subprocess.CalledProcessError,
                            ) as exc:
                                row = dict(
                                    taxa=n, mode=mode, version=version, failure=str(exc)
                                )
                            row["repetition"] = repetition
                            handle.write(json.dumps(row) + "\n")
                            handle.flush()
                            print(
                                n,
                                mode,
                                repetition,
                                version,
                                row.get("seconds", row.get("failure")),
                                flush=True,
                            )
