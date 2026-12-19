"""Reproducible alternating-search study with exhaustive five-tip comparisons."""

import json
import os
import platform
import resource
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree

BASE = Path(__file__).parent


def topologies(tree):
    """Enumerate unique small-tree arrangements using the public move API."""
    found = [tree]
    seen = {tree.get_topology_id()}
    for current in found:
        for neighbor in toytree.mod.iter_nni_n(current, order="sorted"):
            key = neighbor.get_topology_id()
            if key not in seen:
                seen.add(key)
                for node in neighbor[:-1]:
                    node._dist = 0.1
                neighbor._update()
                found.append(neighbor)
    return found


def worker(n, seed, gamma):
    """Record successful, failed, and incomplete searches without selecting cases."""
    make = toytree.rtree.baltree if seed == 17 else toytree.rtree.imbtree
    truth = make(n, treeheight=0.4).unroot()
    generating = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    aln = truth.pcm.simulate_sequence_alignment(
        500, model=generating, rate_mixture=rates, seed=seed, return_type="alignment"
    )
    tree = toytree.rtree.random_topology(n, names=aln.names, seed=seed + 100).unroot()
    for node in tree[:-1]:
        node._dist = 0.1
    tree._update()
    model = toytree.infer.NucleotideModel("HKY85", kappa=2, base_frequencies=[0.25] * 4)
    initial_rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(1.5, 4) if gamma else None
    )
    options = dict(
        model=model,
        rate_mixture=initial_rates,
        fit_parameters=("kappa", "base_frequencies"),
        fit_alpha=gamma,
        max_iter=500,
        full=True,
    )
    record = dict(
        taxa=n,
        sites=500,
        seed=seed,
        gamma=gamma,
        shape="balanced" if seed == 17 else "ladder",
    )
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = toytree.infer.search_sequence_tree_joint(
                tree,
                aln,
                max_cycles=5,
                max_rounds=2,
                max_evaluations=200,
                max_refits=40,
                verify_neighbors=True,
                **options,
            )
            record.update(
                seconds=time.perf_counter() - begin,
                log_likelihood=result["log_likelihood"],
                initial_log_likelihood=result["initial_log_likelihood"],
                stop_reason=result["stop_reason"],
                complete=result["complete"],
                proposals=result["proposals"],
                full_refits=result["full_refits"],
                cycles=result["cycles"],
                errors=result["errors"],
                history=result["history"].to_dict("records"),
                frequencies=result["fitted_model"].base_frequencies.tolist(),
                exchangeabilities=result["fitted_model"].exchangeabilities.tolist(),
                alpha=result["rate_mixture"].alpha,
            )
            record["rf"] = truth.distance.get_treedist_rf(
                result["tree"], normalize=True
            )
            verified = toytree.infer.sequence_tree_loglikelihood(
                result["tree"],
                aln,
                model=result["fitted_model"],
                rate_mixture=result["rate_mixture"],
            )
            assert abs(verified - result["log_likelihood"]) < 1e-7
            assert (np.diff(result["history"].best_log_likelihood) >= 0).all()
            assert result["proposals"] <= 200 and result["full_refits"] <= 40
            record["rescored"] = verified
        except toytree.utils.ToytreeError as exc:
            record["error"] = str(exc)
        if n == 5:
            exhaustive = []
            for topology in topologies(tree):
                row = dict(topology=topology.get_topology_id())
                try:
                    fit = toytree.infer.fit_sequence_tree(topology, aln, **options)
                    check = toytree.infer.sequence_tree_loglikelihood(
                        fit["tree"],
                        aln,
                        model=fit["fitted_model"],
                        rate_mixture=fit["rate_mixture"],
                    )
                    assert abs(check - fit["log_likelihood"]) < 1e-7
                    row["log_likelihood"] = check
                except toytree.utils.ToytreeError as exc:
                    row["error"] = str(exc)
                exhaustive.append(row)
            assert len(exhaustive) == 15
            record["exhaustive"] = exhaustive
            available = [
                r["log_likelihood"] for r in exhaustive if "log_likelihood" in r
            ]
            if available and "log_likelihood" in record:
                record["exhaustive_gap"] = max(available) - record["log_likelihood"]
    record["warnings"] = list(dict.fromkeys(str(x.message) for x in caught))
    record["peak_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    return record


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(
            json.dumps(
                worker(int(sys.argv[1]), int(sys.argv[2]), bool(int(sys.argv[3])))
            )
        )
    else:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        (BASE / "metadata.json").write_text(
            json.dumps(
                dict(
                    python=platform.python_version(),
                    numpy=np.__version__,
                    scipy=scipy.__version__,
                    threads=1,
                    timeout=180,
                    repetitions=1,
                ),
                indent=2,
            )
        )
        cases = [
            (n, seed, gamma) for n in (5, 10) for seed in (17, 29) for gamma in (0, 1)
        ]
        cases.append((30, 17, 0))
        for n, seed, gamma in cases:
            path = BASE / f"{n}-{seed}-{gamma}.json"
            if path.exists():
                continue
            try:
                proc = subprocess.run(
                    [sys.executable, __file__, str(n), str(seed), str(gamma)],
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=180,
                    check=True,
                )
                row = json.loads(proc.stdout)
            except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
                row = dict(error=str(exc))
            path.write_text(json.dumps(row, indent=2))
            print(path.name, row.get("stop_reason", row.get("error")), flush=True)
