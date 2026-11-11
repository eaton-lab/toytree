"""Execute all five predeclared teaching fits without selecting seeds by results."""

import argparse
import json
from functools import partial
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .examples import MANIFEST, flower_example
from .study import ROOT, source_hashes, write


def run(name, output="teaching-v2", cache_dir="/tmp/toytree-nonlinear-teaching-v2"):
    path = ROOT / output / f"{name}.json"
    cache = Path(cache_dir) / f"{name}.pkl"
    if path.exists():
        previous = json.loads(path.read_text())
        if previous.get("finished"):
            if previous["hashes"] == source_hashes():
                return
            raise RuntimeError(
                "Existing source version differs; use a new output directory."
            )
    record = dict(
        example=name,
        started=True,
        finished=False,
        hashes=source_hashes(),
        seed=MANIFEST["examples"][name]["seed"],
        error=None,
    )
    write(path, record)
    try:
        example, obs, spec, means = flower_example(name)
        shape = (
            "linear"
            if name == "linear"
            else "sigmoid"
            if name in ("gradual", "steep")
            else "step"
        )
        fit = example.tree.pcm.pgls_nonlinear_hierarchical(
            ["A", "C"],
            "TF",
            obs,
            assay_spec=spec,
            shape=shape,
            cutoffs="shared" if shape == "linear" else "response_specific",
            cutoff_bounds=(-2, 2),
            num_chains=4,
            num_samples=2000,
            warmup_steps=1000,
            seed=MANIFEST["examples"][name]["seed"] + 1000,
            checkpoint_path=cache,
        )
        fit.diagnostics.to_csv(path.with_suffix(".diagnostics.csv"), index=False)
        record.update(
            complete=fit.complete,
            converged=fit.converged,
            seconds=fit.seconds,
            failures=fit.failures.to_dict("records"),
            chains=4,
            warmup=1000,
            retained=2000,
            cache=str(cache),
            summary={
                k: dict(
                    mean=v.mean(axis=(0, 1)),
                    lower=np.quantile(v, 0.025, axis=(0, 1)),
                    upper=np.quantile(v, 0.975, axis=(0, 1)),
                )
                for k, v in fit.draws.items()
                if k in ("cutoff", "cutoff_difference", "width", "beta", "lambda_")
            },
        )
    except Exception as exc:
        record["error"] = f"{type(exc).__name__}: {exc}"
    record["finished"] = True
    write(path, record)
    print(
        name,
        record.get("complete"),
        record.get("converged"),
        record.get("seconds"),
        record["error"],
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--output", default="teaching-v2")
    parser.add_argument("--cache-dir", default="/tmp/toytree-nonlinear-teaching-v2")
    args = parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        list(
            pool.map(
                partial(run, output=args.output, cache_dir=args.cache_dir),
                MANIFEST["examples"],
            )
        )


if __name__ == "__main__":
    main()
