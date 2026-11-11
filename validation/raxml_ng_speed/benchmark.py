"""Compare end-to-end native ML and external RAxML-NG on matched DNA data."""

import json
import os
from pathlib import Path
import platform
import statistics
import time
import warnings

import numpy as np
import numba
import toytree

OUT = Path(__file__).resolve().parent


def dataset(ntips):
    rng = np.random.default_rng(20261012 + ntips)
    truth = toytree.rtree.unittree(ntips, seed=20261012 + ntips).unroot()
    for node in truth[:-1]:
        node._dist = rng.uniform(0.01, 0.08)
    truth._update()
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.15, 0.35], kappa=3.0
    )
    alignment = truth.pcm.simulate_sequence_alignment(
        1000, model=model, seed=20261012 + ntips, return_type="alignment"
    )
    return truth, alignment


def run(mode, alignment, truth, seed):
    started = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if mode.startswith("native"):
            report = toytree.infer.infer_likelihood_tree(
                alignment,
                model=toytree.infer.NucleotideModel(
                    "HKY85", base_frequencies=[0.25] * 4, kappa=2
                ),
                search_kwargs={
                    "fit_parameters": ("kappa", "base_frequencies"),
                    "search_mode": "fast" if mode == "native-fast" else "standard",
                },
                full=True,
            )
            elapsed = time.perf_counter() - started
            tree = report["tree"]
            result = dict(
                seconds=elapsed,
                likelihood=report["summary"]["log_likelihood"],
                summary=report["summary"],
            )
            independent = toytree.infer.sequence_tree_loglikelihood(
                tree, alignment, model=report["fitted_model"]
            )
            result["independent_likelihood"] = independent
            if abs(independent - result["likelihood"]) > 1e-6:
                raise RuntimeError("Native independent likelihood mismatch")
        else:
            # Charge starting-distance construction to both single-start workflows.
            start = (
                toytree.infer.infer_distance_tree(alignment)
                if mode == "raxml-single"
                else None
            )
            preparation = time.perf_counter() - started
            report = toytree.external.raxml_ng_infer(
                alignment,
                model="HKY",
                starting_tree=start,
                seed=seed,
                threads=1,
                timeout=180,
            )
            elapsed = time.perf_counter() - started
            tree = report["tree"]
            result = dict(
                seconds=elapsed,
                likelihood=report["log_likelihood"],
                caller_seconds=elapsed - preparation,
                process_seconds=report["elapsed_seconds"],
                preparation_seconds=preparation,
                version=report["version"],
                model=report["model"],
            )
    rf = toytree.distance.get_treedist_rf(truth, tree, normalize=True)
    result.update(
        mode=mode,
        ntips=alignment.nseqs,
        nsites=alignment.nsites,
        seed=seed,
        rf_to_truth=float(rf),
        tree=tree.write(),
        warnings=[str(w.message) for w in caught],
    )
    print(
        json.dumps({k: v for k, v in result.items() if k not in ("tree", "model")}),
        flush=True,
    )
    return result


def main():
    available = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {available[0]})
    modes = ["native-standard", "native-fast", "raxml-single", "raxml-default"]
    record = dict(
        python=platform.python_version(),
        numba=numba.__version__,
        toytree=toytree.__version__,
        cpu_affinity=available[0],
        threads=1,
        model="HKY with estimated frequencies and kappa; no gamma",
        nreplicates=0,
        native_search_kwargs={
            "max_cycles": 5,
            "max_rounds": 10,
            "max_evaluations": 1000,
            "max_refits": 100,
        },
        warmups=[],
        runs=[],
    )
    truth, alignment = dataset(10)
    for mode in modes:
        record["warmups"].append(run(mode, alignment, truth, 123))
        (OUT / "results.json").write_text(json.dumps(record, indent=2))
    for ntips in [10, 30, 100]:
        truth, alignment = dataset(ntips)
        alignment.write(OUT / f"hky-{ntips}.fasta")
        truth.write(path=str(OUT / f"hky-{ntips}-truth.nwk"))
        for rep in range(3):
            order = modes[rep:] + modes[:rep]
            for mode in order:
                result = run(mode, alignment, truth, 123 + rep)
                result["repetition"] = rep
                record["runs"].append(result)
                (OUT / "results.json").write_text(json.dumps(record, indent=2))
    medians = {}
    for ntips in [10, 30, 100]:
        medians[str(ntips)] = {
            m: statistics.median(
                r["seconds"]
                for r in record["runs"]
                if r["ntips"] == ntips and r["mode"] == m
            )
            for m in modes
        }
    record["medians"] = medians
    (OUT / "results.json").write_text(json.dumps(record, indent=2))
    print("MEDIANS", json.dumps(medians), flush=True)


if __name__ == "__main__":
    main()
