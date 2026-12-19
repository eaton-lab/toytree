"""Audit reproducible alternating endpoints with independent public NNI fits."""

import json
import os
import platform
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree


def case(n, seed, gamma):
    """Fit a deterministic simulation and independently audit its endpoint."""
    make = toytree.rtree.baltree if seed == 17 else toytree.rtree.imbtree
    truth = make(n, treeheight=0.4).unroot()
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    aln = truth.pcm.simulate_sequence_alignment(
        500, model=model, rate_mixture=rates, seed=seed, return_type="alignment"
    )
    start = toytree.rtree.random_topology(n, names=aln.names, seed=seed + 100).unroot()
    for node in start[:-1]:
        node._dist = 0.1
    start._update()
    initial = toytree.infer.NucleotideModel(
        "HKY85", kappa=2, base_frequencies=[0.25] * 4
    )
    rates = toytree.infer.SiteRateMixture.discrete_gamma(1.5, 4) if gamma else None
    begin = time.perf_counter()
    result = toytree.infer.search_sequence_tree_joint(
        start,
        aln,
        model=initial,
        rate_mixture=rates,
        fit_parameters=("kappa", "base_frequencies"),
        fit_alpha=gamma,
        max_cycles=20,
        max_rounds=2,
        max_evaluations=1500,
        max_refits=200,
        verify_neighbors=True,
        full=True,
    )
    row = dict(
        taxa=n,
        seed=seed,
        gamma=gamma,
        seconds=time.perf_counter() - begin,
        stop=result["stop_reason"],
        errors=result["errors"],
        baseline=result["log_likelihood"],
        tree=result["tree"].write(),
        neighbors=[],
    )
    begin = time.perf_counter()
    # Larger bounded endpoints are also checked to measure prospective cost;
    # they must not be interpreted as missed improvements at coordinate stalls.
    if result["complete"] or n >= 30:
        for tree in toytree.mod.iter_nni_n(result["tree"], order="sorted"):
            item = dict(topology=tree.get_topology_id())
            try:
                fit = toytree.infer.fit_sequence_tree(
                    tree,
                    aln,
                    model=result["fitted_model"],
                    rate_mixture=result["rate_mixture"],
                    fit_parameters=("kappa", "base_frequencies"),
                    fit_alpha=gamma,
                    full=True,
                )
                score = toytree.infer.sequence_tree_loglikelihood(
                    fit["tree"],
                    aln,
                    model=fit["fitted_model"],
                    rate_mixture=fit["rate_mixture"],
                )
                assert abs(score - fit["log_likelihood"]) < 1e-7
                item.update(score=score, gain=score - row["baseline"])
            except toytree.utils.ToytreeError as exc:
                item["error"] = str(exc)
            row["neighbors"].append(item)
    row["audit_seconds"] = time.perf_counter() - begin
    return row


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            row = case(int(sys.argv[1]), int(sys.argv[2]), bool(int(sys.argv[3])))
        row["warnings"] = list(dict.fromkeys(str(w.message) for w in caught))
        print(json.dumps(row))
        sys.exit()
    base = Path(__file__).parent
    (base / "metadata.json").write_text(
        json.dumps(
            dict(
                python=platform.python_version(),
                numpy=np.__version__,
                scipy=scipy.__version__,
                threads=1,
                repetitions=1,
                case_timeout=300,
                note=(
                    "Original eight small cases ran serially in one process; "
                    "larger cases use fresh subprocesses."
                ),
            ),
            indent=2,
        )
    )
    cases = [(n, s, g) for n in (5, 10) for s in (17, 29) for g in (False, True)] + [
        (30, 17, False),
        (60, 17, False),
    ]
    for n, seed, gamma in cases:
        path = Path(__file__).parent / f"{n}-{seed}-{int(gamma)}.json"
        if path.exists():
            continue
        try:
            proc = subprocess.run(
                [sys.executable, __file__, str(n), str(seed), str(int(gamma))],
                env=dict(
                    os.environ,
                    OPENBLAS_NUM_THREADS="1",
                    OMP_NUM_THREADS="1",
                    MKL_NUM_THREADS="1",
                ),
                capture_output=True,
                text=True,
                timeout=300,
                check=True,
            )
            row = json.loads(proc.stdout)
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
            row = dict(taxa=n, seed=seed, gamma=gamma, error=str(exc))
            row["stderr"] = (
                exc.stderr.decode() if isinstance(exc.stderr, bytes) else exc.stderr
            )
        path.write_text(json.dumps(row, indent=2))
        print(
            path.name,
            row.get("stop", row.get("error")),
            max(
                (i.get("gain", -float("inf")) for i in row.get("neighbors", [])),
                default=None,
            ),
            flush=True,
        )
