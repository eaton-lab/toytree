"""Serial matched searches, with 300 seconds per measured repetition.

Usage: python -m validation.fast_search.complete_benchmark 0 [1 ...]
A fresh process is used per repetition for peak-memory isolation; ToyTree kernels
are warmed on a separate small case before READY. One full-case warm-up precedes
five measured pairs. Cold warm-up cost is reported separately.
"""

import csv
import hashlib
import json
import os
import select
import signal
import subprocess
import sys
import time
from pathlib import Path

from .benchmark_snapshot import prepare_snapshot

base = Path("validation/fast_search")
out = Path(os.environ.get("TOYTREE_PARITY_OUTPUT", base / "complete"))
requested_modes = tuple(
    os.environ.get("TOYTREE_PARITY_MODES", "standard,fast,phangorn").split(",")
)
if (
    not requested_modes
    or len(set(requested_modes)) != len(requested_modes)
    or set(requested_modes) - {"standard", "fast", "phangorn"}
):
    raise ValueError("Invalid or duplicate TOYTREE_PARITY_MODES")
manifest_path = Path(
    os.environ.get("TOYTREE_PARITY_MANIFEST", base / "inputs/manifest.json")
)
manifest = json.loads(manifest_path.read_text())
warmups = int(os.environ.get("TOYTREE_PARITY_WARMUPS", "1"))
repetitions = int(os.environ.get("TOYTREE_PARITY_REPETITIONS", "5"))
if repetitions < 1:
    raise ValueError("TOYTREE_PARITY_REPETITIONS must be positive")
if warmups not in (0, 1):
    raise ValueError("TOYTREE_PARITY_WARMUPS must be 0 or 1")
cache_path = prepare_snapshot(
    out,
    {
        "modes": requested_modes,
        "manifest": str(manifest_path),
        "manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        "warmups": warmups,
        "repetitions": repetitions,
    },
)

os.sched_setaffinity(0, {2})
env = {
    **os.environ,
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMBA_CACHE_DIR": cache_path,
}
for index in map(int, sys.argv[1:] or ["0"]):
    case = manifest[index]
    source = out / (case["dataset"] + ".tsv")
    with source.open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["dataset", "fasta", "model", "start"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerow({key: case[key] for key in writer.fieldnames})
    for rep in range(-warmups, repetitions):
        modes = requested_modes if rep % 2 else tuple(reversed(requested_modes))
        for mode in modes:
            prefix = out / f"{case['dataset']}-{mode}-{rep}"
            target = prefix.with_suffix(".tsv" if mode == "phangorn" else ".json")
            if target.exists() or prefix.with_suffix(".failure.json").exists():
                continue
            command = (
                [
                    "/usr/bin/Rscript",
                    str(base / "reference_worker.R"),
                    str(source),
                    str(target),
                ]
                if mode == "phangorn"
                else [
                    sys.executable,
                    "-m",
                    "validation.fast_search.complete_worker",
                    str(index),
                    mode,
                    str(target),
                ]
            )
            process = subprocess.Popen(
                command,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                start_new_session=True,
                text=True,
                bufsize=1,
            )
            started = time.monotonic()
            ready = False
            log = []
            # Warm-up/startup receives its own bounded allowance.
            while time.monotonic() - started < 300:
                available, _, _ = select.select([process.stdout], [], [], 1)
                if available:
                    line = process.stdout.readline()
                    if line:
                        log.append(line)
                        if line.strip() == "READY":
                            ready = True
                            break
                    elif process.poll() is not None:
                        break
            try:
                if not ready and process.poll() is None:
                    raise subprocess.TimeoutExpired(command, 300)
                stdout, stderr = process.communicate(timeout=300)
                log.append(stdout)
                status = dict(returncode=process.returncode)
                if process.returncode:
                    prefix.with_suffix(".failure.json").write_text(json.dumps(status))
            except KeyboardInterrupt:
                if process.poll() is None:
                    os.killpg(process.pid, signal.SIGKILL)
                process.communicate()
                prefix.with_suffix(".failure.json").write_text(
                    json.dumps({"interrupted": True})
                )
                raise
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                stdout, stderr = process.communicate()
                log.append(stdout)
                status = dict(
                    timeout=True,
                    phase="search" if ready else "startup",
                    limit_seconds=300,
                )
                prefix.with_suffix(".failure.json").write_text(json.dumps(status))
            prefix.with_suffix(".log").write_text("".join(log) + stderr)
            print(case["dataset"], rep, mode, status, flush=True)
