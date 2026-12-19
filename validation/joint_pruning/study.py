"""Fresh-process comparison of complete fits before and after pruning changes."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).parent
spec = importlib.util.spec_from_file_location(
    "reliability_study", BASE.parent / "joint_fit_reliability/study.py"
)
helper = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, helper)


def worker(config):
    """Swap only the pruning context for the paired reference run."""
    if config["implementation"] in ("before", "normalization"):
        spec = importlib.util.spec_from_file_location(
            "toytree.infer.src._pruning_reference", BASE / "reference_sequence_tree.py"
        )
        ref = importlib.util.module_from_spec(spec)
        from validation.inference_cleanup.import_snapshot import exec_snapshot
        exec_snapshot(spec, ref)
        if config["implementation"] == "normalization":
            ref._normalized = helper.fitter._normalized
        helper.fitter._SequencePruning = ref._SequencePruning
    return helper.worker(config)


def run(name, config):
    """Save complete outcomes, including failures and five-minute timeouts."""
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
    path.write_text(json.dumps(row, indent=2) + "\n")
    print(name, row.get("error", "finished"), flush=True)


if __name__ == "__main__":
    phase = sys.argv[1]
    if phase == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    elif phase == "benchmark":
        for n in (30, 100):
            for gamma in (False, True):
                for implementation in ("before", "after"):
                    for repetition in range(4):
                        run(
                            f"bench-{n}-{int(gamma)}-{implementation}-{repetition}",
                            dict(
                                task="benchmark",
                                n=n,
                                gamma=gamma,
                                wrong=False,
                                implementation=implementation,
                                repetition=repetition,
                            ),
                        )
    elif phase == "ablation":
        for repetition in range(4):
            run(
                f"ablation-{repetition}",
                dict(
                    task="benchmark",
                    n=100,
                    gamma=True,
                    wrong=False,
                    implementation="normalization",
                    repetition=repetition,
                ),
            )
    elif phase == "recovery":
        for wrong in (False, True):
            run(
                f"recovery-60-{int(wrong)}",
                dict(
                    task="fit",
                    n=60,
                    sites=2000,
                    shape="ladder",
                    gamma=True,
                    seed=29,
                    wrong=wrong,
                    implementation="after",
                ),
            )
    elif phase == "hard":
        for n in (30, 60):
            for implementation in ("before", "after"):
                run(
                    f"hard-{n}-{implementation}",
                    dict(
                        task="benchmark",
                        n=n,
                        sites=2000,
                        shape="ladder",
                        gamma=True,
                        wrong=False,
                        implementation=implementation,
                    ),
                )
