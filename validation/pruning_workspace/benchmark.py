"""Interleaved fresh-process pruning/refit/search timing with explicit failures."""

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from validation.empirical_search.study import run

BASE = Path(__file__).resolve().parent


def warm():
    """Warm both category-weight signatures and parameter-gradient handling."""
    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.3);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGT\n>b\nATGT\n>c\nTCGA\n>d\nTCGT\n"
    )
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
    )
    for mix in [None, toytree.infer.SiteRateMixture.discrete_gamma(0.7)]:
        context = _SequencePruning(tree, alignment, model, "likelihood", mix)
        context.evaluate(
            np.array([n.dist for n in tree]),
            True,
            coordinates.derivatives(coordinates.starts),
        )


def worker(case, backend):
    """Return a numerical result, elapsed time, and total process high-water RSS."""
    os.environ["TOYTREE_PRUNING_BACKEND"] = backend
    os.environ["TOYTREE_NNI_BACKEND"] = "numpy"
    before = time.perf_counter()
    warm()
    warm_seconds = time.perf_counter() - before
    if case in ("woodmouse", "laurasiatherian"):
        row = run(
            (
                case,
                "distance" if case == "woodmouse" else "73",
                "small" if case == "woodmouse" else "large",
            )
        )
    else:
        size = 30 if case == "gamma30" else 100
        tree = toytree.rtree.unittree(size, seed=4)
        for node in tree:
            node._dist *= 0.4
        tree._update()
        model = toytree.infer.NucleotideModel(
            "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
        mixture = (
            toytree.infer.SiteRateMixture.discrete_gamma(0.7)
            if case == "gamma30"
            else None
        )
        alignment = tree.pcm.simulate_sequence_alignment(
            2000, model=model, rate_mixture=mixture, seed=8, return_type="alignment"
        )
        initial = tree.write()
        start = time.perf_counter()
        try:
            fitted = toytree.infer.fit_sequence_tree(
                tree,
                alignment,
                model=model,
                rate_mixture=mixture,
                fit_parameters=("kappa", "base_frequencies")
                if case == "gamma30"
                else (),
                full=True,
            )
            checked = toytree.infer.sequence_tree_loglikelihood(
                fitted["tree"],
                alignment,
                model=fitted.get("fitted_model", model),
                rate_mixture=fitted.get("rate_mixture", mixture),
            )
            np.testing.assert_allclose(
                checked, fitted["log_likelihood"], rtol=0, atol=1e-7
            )
            row = dict(
                status="returned",
                score=checked,
                tree=fitted["tree"].write(dist_formatter="%.17g"),
                topology_id=fitted["tree"].get_topology_id(),
                evaluations=fitted["solver"]["evaluations"],
                iterations=fitted["solver"]["iterations"],
                likelihood_evaluations=fitted["solver"]["total_likelihood_evaluations"],
                frequencies=fitted["base_frequencies"].tolist(),
                exchangeabilities=fitted["exchangeabilities"].tolist(),
            )
        except Exception as exc:
            row = dict(status="error", error=type(exc).__name__ + ": " + str(exc))
        row["seconds"] = time.perf_counter() - start
        assert tree.write() == initial
    row.update(
        backend=backend,
        case=case,
        warm_seconds=warm_seconds,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        load=os.getloadavg(),
    )
    return row


def main():
    """Run independent repetitions with alternating backend order."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", nargs=2)
    parser.add_argument("--case", default="woodmouse")
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(*args.worker)))
        return
    output = BASE / "runs"
    output.mkdir(exist_ok=True)
    for repeat in range(3):
        for backend in ["numpy", "numba"] if repeat % 2 == 0 else ["numba", "numpy"]:
            path = output / f"{args.case}-{backend}-{repeat}.json"
            if path.exists():
                continue
            try:
                proc = subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "validation.pruning_workspace.benchmark",
                        "--worker",
                        args.case,
                        backend,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=300,
                )
                result = (
                    json.loads(proc.stdout)
                    if proc.returncode == 0
                    else dict(
                        status="process_error",
                        returncode=proc.returncode,
                        stderr=proc.stderr,
                    )
                )
            except subprocess.TimeoutExpired:
                result = dict(status="timeout", limit_seconds=300)
            result["repeat"] = repeat
            path.write_text(json.dumps(result, indent=2) + "\n")
            print(path.name, result.get("status"), result.get("seconds"), flush=True)


if __name__ == "__main__":
    main()
