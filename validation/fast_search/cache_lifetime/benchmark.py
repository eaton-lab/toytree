"""Serial fresh-process paired runtime/RSS measurements with bounded calls."""

import hashlib
import json
import os
import select
import signal
import subprocess
import sys
import time
from pathlib import Path

base = Path(__file__).parent
out = base / "results"
out.mkdir(exist_ok=True)
manifest = json.loads(Path("validation/fast_search/inputs/manifest.json").read_text())
env = {
    **os.environ,
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}
(out / "source-manifest.json").write_text(
    json.dumps(
        {
            str(p): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [
                base / "reference.py",
                Path("toytree/infer/src/search/_sequence_fast_search.py"),
            ]
        },
        indent=2,
    )
    + "\n"
)
os.sched_setaffinity(0, {2})
for index in map(int, sys.argv[1:] or ["8"]):
    case = manifest[index]
    for rep in range(-1, 5):
        for mode in ["before", "after"] if rep % 2 else ["after", "before"]:
            prefix = out / f'{case["dataset"]}-{mode}-{rep}'
            target = prefix.with_suffix(".json")
            if target.exists() or prefix.with_suffix(".failure.json").exists():
                continue
            command = [
                sys.executable,
                "-m",
                "validation.fast_search.cache_lifetime.worker",
                str(index),
                mode,
                str(target),
            ]
            process = subprocess.Popen(
                command,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                bufsize=1,
                start_new_session=True,
            )
            started = time.monotonic()
            ready, log = False, []
            try:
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
                if not ready and process.poll() is None:
                    raise subprocess.TimeoutExpired(command, 300)
                stdout, stderr = process.communicate(timeout=300)
                log.append(stdout)
                status = dict(returncode=process.returncode)
                if process.returncode:
                    prefix.with_suffix(".failure.json").write_text(json.dumps(status))
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as exc:
                os.killpg(process.pid, signal.SIGKILL)
                stdout, stderr = process.communicate()
                log.append(stdout)
                status = dict(
                    failed=True,
                    phase="search" if ready else "startup",
                    reason=type(exc).__name__,
                )
                prefix.with_suffix(".failure.json").write_text(json.dumps(status))
                if isinstance(exc, KeyboardInterrupt):
                    raise
            prefix.with_suffix(".log").write_text("".join(log) + stderr)
            print(case["dataset"], rep, mode, status, flush=True)
