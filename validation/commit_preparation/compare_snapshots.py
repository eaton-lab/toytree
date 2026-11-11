"""Repeat warmed workflow benchmarks in before/after/after/before order.

Both source trees must contain validation/inference_cleanup/benchmark.py. The
runner uses this Python environment, restricts BLAS threads, and optionally pins
each subprocess to one CPU. It retains every result, without selecting the
fastest run or changing scientific checks. Use a quiet machine for comparisons.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpu", type=int)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    program = """
import os, runpy, sys
source, output, cpu = sys.argv[1:]
if cpu:
    os.sched_setaffinity(0, {int(cpu)})
sys.path.insert(0, source)
script = source + '/validation/inference_cleanup/benchmark.py'
sys.argv = [script, output]
runpy.run_path(script, run_name='__main__')
"""
    for label, number in [("before", 1), ("after", 1), ("after", 2), ("before", 2)]:
        source = getattr(args, label).resolve()
        output = (args.output / f"{label}-{number}.json").resolve()
        env = {
            **os.environ,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "PYTHONPATH": str(source),
        }
        subprocess.run(
            [sys.executable, "-c", program, str(source), str(output),
             "" if args.cpu is None else str(args.cpu)],
            cwd=source, env=env, check=True,
        )


if __name__ == "__main__":
    main()
