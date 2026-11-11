"""Measure threshold infrastructure costs without claiming posterior convergence.

Run from the repository root, for example::

    python -m validation.pcm_inference.benchmark_threshold --output report.json

Each tree/storage case runs in a fresh spawned process. Summaries compare the
retained scalar reference with the batched implementation on identical draws.
Short chains deliberately measure computation, not statistical calibration.
"""

import argparse
import importlib
import json
import multiprocessing
import platform
import resource
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src._shared._mcmc_diagnostics import diagnostic_chunk_size
from toytree.pcm.src.threshold._threshold_execution import provenance


def benchmark_case(config):
    """Profile one isolated case, retaining failed mixing checks in the report."""
    module = importlib.import_module(
        "toytree.pcm.src.threshold.fit_discrete_threshold_mcmc"
    )
    tree = getattr(toytree.rtree, config["shape"])(config["ntips"], treeheight=1.0)
    rng = np.random.default_rng(184)
    liability = np.zeros(tree.nnodes)
    for node in tree.traverse("preorder"):
        if node.up is not None:
            liability[node.idx] = (
                liability[node.up.idx] + np.sqrt(node.dist) * rng.normal()
            )
    data = pd.Series(
        np.searchsorted([0.0, 1.0], liability[: tree.ntips]), index=range(tree.ntips)
    )
    timings = []
    original = module.sample_chains

    def timed_sampler(*args, **kwargs):
        start = time.perf_counter()
        result = original(*args, **kwargs)
        timings.append(time.perf_counter() - start)
        return result

    module.sample_chains = timed_sampler
    with tempfile.TemporaryDirectory(prefix="threshold-benchmark-") as directory:
        start = time.perf_counter()
        fit = tree.pcm.fit_discrete_threshold_mcmc(
            data,
            3,
            nchains=2,
            nsteps=400,
            burnin=100,
            thin=2,
            seed=917,
            njobs=config["njobs"],
            storage_path=directory if config["storage"] else None,
            checkpoint_interval=100,
        )
        total = time.perf_counter() - start
        values = fit.group_liability_draws
        fixed = np.zeros(values.shape[-1], dtype=bool)
        scalar, batched = [], []
        chunk = diagnostic_chunk_size(*values.shape[:2])
        for _ in range(config["repeats"]):
            start = time.perf_counter()
            reference = [
                module._summarize(values[:, :, i], False, True)
                for i in range(values.shape[-1])
            ]
            scalar.append(time.perf_counter() - start)
            start = time.perf_counter()
            actual = []
            for index in range(0, values.shape[-1], chunk):
                actual.extend(
                    module._summarize_block(
                        values[:, :, index : index + chunk],
                        fixed[index : index + chunk],
                        True,
                    )
                )
            batched.append(time.perf_counter() - start)
            for left, right in zip(reference, actual):
                assert left["status"] == right["status"]
                for key in (
                    "rhat",
                    "ess_bulk",
                    "ess_tail",
                    "mcse_mean",
                    "mean",
                    "lower",
                    "upper",
                ):
                    np.testing.assert_allclose(
                        left[key], right[key], rtol=2e-11, atol=2e-12, equal_nan=True
                    )
        start = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            tree.pcm.infer_ancestral_states_discrete_threshold(data, 3, model_fit=fit)
        reconstruction = time.perf_counter() - start
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if platform.system() != "Darwin":
            peak *= 1024
        result = dict(
            **config,
            complete=fit.complete,
            converged=fit.converged,
            sampling_seconds=timings[0],
            fitting_seconds=total,
            reconstruction_seconds=reconstruction,
            scalar_summary_seconds=scalar,
            batched_summary_seconds=batched,
            summary_speedup=float(np.median(scalar) / np.median(batched)),
            draw_bytes=values.nbytes + fit.threshold_draws.nbytes,
            peak_process_rss_bytes=int(peak),
            stored_bytes=sum(
                p.stat().st_size for p in Path(directory).rglob("*") if p.is_file()
            ),
            category_counts=data.value_counts().sort_index().to_dict(),
        )
        del values, fit
    return result


def benchmark_memory():
    """Summarize a 500 MiB mapped trace without materializing the whole array."""
    from toytree.pcm.src.threshold._threshold_execution import _release_pages

    module = importlib.import_module(
        "toytree.pcm.src.threshold.fit_discrete_threshold_mcmc"
    )
    shape = (4, 2000, 8191)
    rng = np.random.default_rng(1729)
    start = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="threshold-memory-") as directory:
        draws = np.lib.format.open_memmap(
            Path(directory) / "draws.npy", mode="w+", dtype="float64", shape=shape
        )
        flat = draws.reshape(-1)
        for index in range(0, flat.size, 1_000_000):
            end = min(flat.size, index + 1_000_000)
            flat[index:end] = rng.normal(size=end - index)
            draws.flush()
            _release_pages(draws)
        del flat
        generation_seconds = time.perf_counter() - start
        generation_rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        chunk = diagnostic_chunk_size(*shape[:2])
        start = time.perf_counter()
        finite = True
        for index in range(0, shape[-1], chunk):
            block = draws[:, :, index : index + chunk]
            summaries = module._summarize_block(
                block, np.zeros(block.shape[-1], dtype=bool), True
            )
            finite &= all(np.isfinite(row["mcse_mean"]) for row in summaries)
            del block, summaries
            _release_pages(draws)
        elapsed = time.perf_counter() - start
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if platform.system() != "Darwin":
            peak *= 1024
        result = dict(
            kind="Synthetic independent draws; memory check only",
            shape=shape,
            draw_bytes=draws.nbytes,
            peak_process_rss_bytes=int(peak),
            generation_peak_rss_bytes=int(
                generation_rss * (1 if platform.system() == "Darwin" else 1024)
            ),
            chunk_columns=chunk,
            summary_seconds=elapsed,
            generation_seconds=generation_seconds,
            finite_mcse=bool(finite),
            bounded_memory_passed=bool(peak < 0.8 * draws.nbytes),
            environment=provenance(),
        )
        del draws
    return result


def main():
    """Run isolated cases sequentially so timings are not competing with each other."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tips", nargs="+", type=int, default=[64, 512, 4096])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument(
        "--memory-only",
        action="store_true",
        help="Measure bounded summaries of a 500 MiB mapped trace.",
    )
    args = parser.parse_args()
    if args.memory_only:
        with ProcessPoolExecutor(
            max_workers=1, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            result = pool.submit(benchmark_memory).result()
        args.output.write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result), flush=True)
        if not result["bounded_memory_passed"] or not result["finite_mcse"]:
            raise SystemExit("Mapped summary memory check failed.")
        return
    records = []
    for shape in ("baltree", "imbtree"):
        for ntips in args.tips:
            for storage, njobs in ((False, 1), (True, 2)):
                config = dict(
                    shape=shape,
                    ntips=ntips,
                    storage=storage,
                    njobs=njobs,
                    repeats=args.repeats,
                )
                with ProcessPoolExecutor(
                    max_workers=1, mp_context=multiprocessing.get_context("spawn")
                ) as pool:
                    result = pool.submit(benchmark_case, config).result()
                records.append(result)
                print(json.dumps(result), flush=True)
    args.output.write_text(
        json.dumps(
            dict(
                kind="Computational benchmark; not calibration evidence",
                environment=provenance(),
                cases=records,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
