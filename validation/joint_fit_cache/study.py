"""Compare cached joint verification with the frozen full-pruning verifier."""

import importlib.util
import json
import os
import platform
import resource
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy

BASE = Path(__file__).parent
spec = importlib.util.spec_from_file_location(
    "reliability_study", BASE.parent / "joint_fit_reliability" / "study.py"
)
helper = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, helper)


def worker(config):
    """Use identical simulations and full rescoring for either verifier."""
    if config["implementation"] == "full":
        spec = importlib.util.spec_from_file_location(
            "toytree.infer.src._joint_cache_reference", BASE / "parameters_before.py"
        )
        reference = importlib.util.module_from_spec(spec)
        from validation.inference_cleanup.import_snapshot import exec_snapshot
        exec_snapshot(spec, reference)

        def full(*args, **kwargs):
            kwargs.pop("probe_factory", None)
            return reference.joint_fit(*args, **kwargs)

        helper.fitter.joint_fit = full
    row = helper.worker(config)
    row["peak_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    return row


def run(name, config):
    """Preserve timeouts and errors, and resume completed fresh-process runs."""
    path = BASE / f"{name}.json"
    if path.exists():
        return
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    try:
        result = subprocess.run(
            [sys.executable, __file__, "worker", json.dumps(config)],
            env=env,
            capture_output=True,
            text=True,
            check=True,
            timeout=300,
        )
        row = json.loads(result.stdout)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        row = dict(config=config, error=str(exc), stderr=str(exc.stderr))
    path.write_text(json.dumps(row, indent=2))
    print(name, row.get("error", row.get("stop", "finished")), flush=True)


if __name__ == "__main__":
    phase = sys.argv[1]
    if phase == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    else:
        (BASE / "environment.json").write_text(
            json.dumps(
                dict(
                    python=platform.python_version(),
                    numpy=np.__version__,
                    scipy=scipy.__version__,
                    platform=platform.platform(),
                    threads=1,
                    timeout=300,
                ),
                indent=2,
            )
        )
        if phase == "recovery":
            run("initial60", dict(task="fit", implementation="cached", n=60))
            for first in range(0, 54, 9):
                run(
                    f"neighbors-{first}",
                    dict(
                        task="neighbors",
                        implementation="cached",
                        n=30,
                        first=first,
                    ),
                )
            run("search30", dict(task="endpoint", implementation="cached", n=30))
        elif phase == "benchmark":
            for n in (30, 100):
                for gamma in (False, True):
                    for implementation in ("full", "cached"):
                        for repetition in range(4):
                            run(
                                f"benchmark-{n}-{int(gamma)}-{implementation}-{repetition}",
                                dict(
                                    task="benchmark",
                                    implementation=implementation,
                                    n=n,
                                    gamma=gamma,
                                    wrong=False,
                                    repetition=repetition,
                                ),
                            )
