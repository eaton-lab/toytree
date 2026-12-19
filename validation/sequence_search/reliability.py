"""Audit local screening and starting-tree sensitivity in fresh processes."""

import json
import os
import resource
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import scipy
import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

BASE = Path(__file__).parent


def exhaustive_topologies(tree):
    """Enumerate small unrooted topology space using the independent move API."""
    queue = [tree]
    seen = {tree.get_topology_id()}
    for current in queue:
        for neighbor in toytree.mod.iter_nni_n(current, n=1, order="sorted"):
            key = neighbor.get_topology_id()
            if key not in seen:
                seen.add(key)
                for node in neighbor[:-1]:
                    node._dist = 0.1
                neighbor._update()
                queue.append(neighbor)
    return queue


def audit_neighbors(tree, alignment, score, mixture):
    """Refit every alternative, including those rejected by five-edge screening."""
    cache = EdgeLikelihoodCache(tree, alignment, rate_mixture=mixture)
    rows = []
    for local in cache.neighborhoods():
        row = dict(edge=[local.u, local.v], order=local.order)
        with warnings.catch_warnings(record=True) as caught:
            try:
                lengths, local_score = local.fit(10, 500, 1e-6)
                candidate = cache.materialize(local, lengths)
                fit = toytree.infer.fit_sequence_tree(
                    candidate, alignment, rate_mixture=mixture, full=True
                )
                verified = toytree.infer.sequence_tree_loglikelihood(
                    fit["tree"], alignment, rate_mixture=mixture
                )
                if abs(verified - fit["log_likelihood"]) > 1e-6:
                    raise RuntimeError("Full refit verification mismatch")
                local_gain, full_gain = local_score - score, verified - score
                row.update(
                    local_gain=local_gain,
                    full_gain=full_gain,
                    screened_out=local_gain <= 1e-6,
                    missed_improvement=local_gain <= 1e-6 and full_gain > 1e-6,
                    missed_above_numerical_margin=local_gain <= 1e-6
                    and full_gain > 1e-3,
                )
            except (
                toytree.utils.ToytreeError,
                RuntimeError,
                FloatingPointError,
            ) as exc:
                row["error"] = str(exc)
        row["warnings"] = [str(x.message) for x in caught]
        rows.append(row)
    return rows


def run_case(n, shape, scenario, seed):
    """Compare BIONJ, random starts, and increasing NNI walk lengths."""
    started = time.perf_counter()
    generator = toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree
    truth = generator(n, treeheight=0.4).unroot()
    sites = 200 if scenario == "short_gamma" else 1000
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.5)
        if scenario == "short_gamma"
        else None
    )
    alignment = truth.pcm.simulate_sequence_alignment(
        sites, seed=seed, rate_mixture=mixture, return_type="alignment"
    )
    labels = truth.get_tip_labels()
    distances = toytree.infer.sequence_distance_matrix(alignment, model="JC69")
    joining = toytree.infer.matrix_to_bionj(distances)
    joining = toytree.infer.fit_distance_tree(joining, distances)
    starts, sources = [joining], ["bionj"]
    rng = np.random.default_rng(seed)
    for steps in (1, 5, 20):
        current = truth.copy()
        for _ in range(steps):
            neighbors = list(toytree.mod.iter_nni_n(current, n=1, order="sorted"))
            current = neighbors[int(rng.integers(len(neighbors)))]
        for node in current[:-1]:
            node._dist = 0.1
        current._update()
        starts.append(current)
        sources.append(f"nni_walk_{steps}")
    with warnings.catch_warnings(record=True) as caught:
        result = toytree.infer.search_sequence_tree_multistart(
            starts,
            alignment,
            n_random=2,
            seed=seed,
            rate_mixture=mixture,
            max_rounds=10,
            max_evaluations=1000,
            full=True,
        )
    sources += ["random_0", "random_1"]
    rows = []
    audits = []
    seen = set()
    for i, record in result["starts"].iterrows():
        row = record.to_dict()
        row.update(start=int(i), source=sources[i])
        fit = result["results"][i]
        if fit is not None:
            row.update(
                tree=fit["tree"].write(),
                initial_tree=fit["initial_fit"]["tree"].write(),
                rf=truth.distance.get_treedist_rf(fit["tree"]),
                recovered=fit["tree"].get_topology_id() == truth.get_topology_id(),
                initial_rf=truth.distance.get_treedist_rf(fit["initial_fit"]["tree"]),
            )
            key = fit["tree"].get_topology_id()
            if n == 6 and key not in seen:
                seen.add(key)
                audits.append(
                    dict(
                        start=int(i),
                        topology=key,
                        stop_reason=fit["stop_reason"],
                        neighbors=audit_neighbors(
                            fit["tree"], alignment, fit["log_likelihood"], mixture
                        ),
                    )
                )
        rows.append(row)
    exhaustive = []
    if n == 6:
        for candidate in exhaustive_topologies(truth):
            with warnings.catch_warnings(record=True):
                try:
                    fit = toytree.infer.fit_sequence_tree(
                        candidate, alignment, rate_mixture=mixture, full=True
                    )
                    exhaustive.append(
                        dict(
                            topology=candidate.get_topology_id(),
                            log_likelihood=fit["log_likelihood"],
                        )
                    )
                except toytree.utils.ToytreeError as exc:
                    exhaustive.append(
                        dict(topology=candidate.get_topology_id(), error=str(exc))
                    )
    finite = [r["log_likelihood"] for r in exhaustive if "log_likelihood" in r]
    return dict(
        taxa=n,
        shape=shape,
        scenario=scenario,
        seed=seed,
        sites=sites,
        truth=truth.write(),
        alignment=alignment.to_dict() if n == 6 else None,
        starts=rows,
        best_start=result["best_start"],
        complete=result["complete"],
        best_log_likelihood=result["log_likelihood"],
        exhaustive=exhaustive,
        exhaustive_gap=max(finite) - result["log_likelihood"] if finite else None,
        audits=audits,
        warnings=[str(x.message) for x in caught],
        seconds=time.perf_counter() - started,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        python=sys.version,
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads={
            k: os.getenv(k)
            for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        n, shape, scenario, seed = sys.argv[1:]
        try:
            row = run_case(int(n), shape, scenario, int(seed))
        except Exception as exc:
            row = dict(
                taxa=int(n),
                shape=shape,
                scenario=scenario,
                seed=int(seed),
                error=str(exc),
            )
        print(json.dumps(row))
    else:
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        with (BASE / "reliability.jsonl").open("w") as stream:
            for n in (6, 12):
                for shape in ("balanced", "unbalanced"):
                    for scenario in ("long_homogeneous", "short_gamma"):
                        for seed in (17, 29):
                            try:
                                run = subprocess.run(
                                    [
                                        sys.executable,
                                        __file__,
                                        str(n),
                                        shape,
                                        scenario,
                                        str(seed),
                                    ],
                                    capture_output=True,
                                    text=True,
                                    timeout=300,
                                    env=env,
                                    check=True,
                                )
                                row = json.loads(run.stdout)
                            except subprocess.TimeoutExpired:
                                row = dict(
                                    taxa=n,
                                    shape=shape,
                                    scenario=scenario,
                                    seed=seed,
                                    timeout_seconds=300,
                                )
                            stream.write(json.dumps(row) + "\n")
                            stream.flush()
                            print(
                                n,
                                shape,
                                scenario,
                                seed,
                                row.get("seconds"),
                                row.get("error"),
                                flush=True,
                            )
