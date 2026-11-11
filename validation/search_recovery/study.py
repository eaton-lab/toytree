"""Matched-budget search strategies and independently enumerated references."""

import importlib.util
import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import toytree

BASE = Path(__file__).parent
spec = importlib.util.spec_from_file_location(
    "prior_reliability", BASE.parent / "sequence_search/reliability.py"
)
prior = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, prior)
spec = importlib.util.spec_from_file_location(
    "toytree.infer.src._experimental_search", BASE / "experimental_sequence_search.py"
)
experimental = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, experimental)


def data(n, scenario, seed):
    """Create matched simulated observations and two contrasting starts."""
    maker = (
        toytree.rtree.imbtree if scenario == "ladder_gamma" else toytree.rtree.baltree
    )
    truth = maker(n, treeheight=0.4).unroot()
    for node in truth[:-1]:
        if not node.is_leaf() and scenario != "ladder_gamma":
            node._dist *= 0.1
        elif scenario == "unequal_gamma":
            node._dist *= [0.15, 1, 3, 0.4][node.idx % 4]
    truth._update()
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.5, 4)
        if scenario in ("unequal_gamma", "ladder_gamma")
        else None
    )
    alignment = truth.pcm.simulate_sequence_alignment(
        200 if scenario == "ladder_gamma" else 300,
        seed=seed,
        rate_mixture=mixture,
        return_type="alignment",
    )
    # p distances remain finite even if a correction is saturated in short data.
    distances = toytree.infer.sequence_distance_matrix(alignment)
    joining = toytree.infer.matrix_to_bionj(distances)
    joining = toytree.infer.fit_distance_tree(joining, distances)
    random = toytree.rtree.random_topology(
        n, names=alignment.names, seed=seed + 100
    ).unroot()
    for node in random[:-1]:
        node._dist = 0.1
    random._update()
    starts = {"bionj": joining, "random": random}
    if n == 6 and scenario == "ladder_gamma" and seed == 29:
        saved = [
            json.loads(line)
            for line in (BASE.parent / "sequence_search/reliability.jsonl")
            .read_text()
            .splitlines()
        ]
        saved = next(
            r
            for r in saved
            if r["taxa"] == 6
            and r["shape"] == "unbalanced"
            and r["scenario"] == "short_gamma"
            and r["seed"] == 29
        )
        assert alignment.to_dict() == saved["alignment"]
        endpoints = json.loads(
            (BASE.parent / "sequence_search/escape_study.json").read_text()
        )
        endpoint = next(
            r
            for r in endpoints
            if r["case"] == "6-tip-local-optimum" and r["strategy"] == "screen"
        )
        starts["saved"] = toytree.tree(endpoint["tree"])
    return truth, alignment, mixture, starts


def score(tree, alignment, mixture):
    """Independently evaluate the returned likelihood with complete pruning."""
    return toytree.infer.sequence_tree_loglikelihood(
        tree, alignment, rate_mixture=mixture
    )


def exhaustive(config):
    """Fit all 105 unrooted topologies from two separate branch starts."""
    truth, aln, mix, _ = data(config["n"], config["scenario"], config["seed"])
    trees = prior.exhaustive_topologies(truth)
    assert len(trees) == 105 and len({t.get_topology_id() for t in trees}) == 105
    rows = []
    for tree in trees:
        fits = []
        for length in (0.03, 0.3):
            candidate = tree.copy()
            for node in candidate[:-1]:
                node._dist = length
            candidate._update()
            try:
                fit = toytree.infer.fit_sequence_tree(
                    candidate, aln, rate_mixture=mix, full=True
                )
                value = score(fit["tree"], aln, mix)
                assert abs(value - fit["log_likelihood"]) < 1e-7
                fits.append(
                    dict(
                        start_length=length,
                        score=value,
                        tree=fit["tree"].write(dist_formatter="%.17g"),
                    )
                )
            except toytree.utils.ToytreeError as exc:
                fits.append(dict(start_length=length, error=str(exc)))
        rows.append(dict(topology=tree.get_topology_id(), fits=fits))
    return dict(topologies=rows)


def one_search(tree, aln, mix, proposals, refits, **options):
    """Run one bounded search with identical optimization controls."""
    refit_all = options.pop("refit_all", False)
    search = (
        experimental.search_sequence_tree
        if refit_all
        else toytree.infer.search_sequence_tree
    )
    if refit_all:
        options["refit_all"] = True
    return search(
        tree,
        aln,
        rate_mixture=mix,
        max_rounds=30,
        max_evaluations=proposals,
        max_refits=refits,
        full=True,
        **options,
    )


def worker(config):
    """Run one independent dataset/strategy with explicit outcome reporting."""
    started = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        if config["strategy"] == "exhaustive":
            row = exhaustive(config)
        else:
            n, seed = config["n"], config["seed"]
            truth, aln, mix, starts = data(n, config["scenario"], seed)
            tree = starts[config["start"]]
            original = tree.write()
            proposals, refits = (
                (120, 60) if n == 6 else ((180, 80) if n == 12 else (180, 40))
            )
            factor = config.get("budget_factor", 1)
            proposals *= factor
            refits *= factor
            strategy = config["strategy"]
            initial_errors = []
            if strategy in ("screened", "audit", "all"):
                result = one_search(
                    tree,
                    aln,
                    mix,
                    proposals,
                    refits,
                    verify_neighbors=strategy == "audit",
                    refit_all=strategy == "all",
                )
                runs = [result]
            elif strategy == "independent":
                extra = toytree.rtree.random_topology(
                    n, names=aln.names, seed=seed + 200
                ).unroot()
                for node in extra[:-1]:
                    node._dist = 0.1
                extra._update()
                runs = []
                for t in (tree, extra):
                    try:
                        runs.append(
                            one_search(
                                t,
                                aln,
                                mix,
                                proposals // 2,
                                refits // 2,
                                verify_neighbors=True,
                            )
                        )
                    except toytree.utils.ToytreeError as exc:
                        initial_errors.append(str(exc))
                if not runs:
                    raise toytree.utils.ToytreeError("All independent starts failed.")
                result = max(runs, key=lambda r: r["log_likelihood"])
            else:
                outer = toytree.infer.search_sequence_tree_perturb(
                    tree,
                    aln,
                    rate_mixture=mix,
                    n_perturbations=2,
                    perturbation_steps=3,
                    seed=seed + 300,
                    max_rounds=30,
                    max_evaluations=proposals,
                    max_refits=refits,
                    max_evaluations_per_attempt=proposals // 3,
                    max_refits_per_attempt=refits // 3,
                    full=True,
                )
                result = outer["best_result"]
                runs = [r for r in outer["results"] if r is not None]
            value = score(result["tree"], aln, mix)
            assert abs(value - result["log_likelihood"]) < 1e-7
            usedp = sum(r["proposals"] for r in runs)
            usedf = sum(r["full_refits"] for r in runs) + len(initial_errors)
            if strategy == "perturb":
                usedp, usedf = outer["proposals"], outer["full_refits"]
            assert usedp <= proposals and usedf <= refits
            assert tree.write() == original
            row = dict(
                score=value,
                tree=result["tree"].write(dist_formatter="%.17g"),
                topology=result["tree"].get_topology_id(),
                rf=truth.distance.get_treedist_rf(result["tree"], normalize=True),
                proposals=usedp,
                full_refits=usedf,
                proposal_limit=proposals,
                refit_limit=refits,
                stop=result["stop_reason"],
                run_stops=[r["stop_reason"] for r in runs]
                + ["initial_fit_failure"] * len(initial_errors),
                errors=[e for r in runs for e in r["errors"]] + initial_errors,
                neighborhood_verified=result["neighborhood_verified"],
            )
    row.update(
        config=config,
        seconds=time.perf_counter() - started,
        warnings=list(dict.fromkeys(str(w.message) for w in caught)),
    )
    return row


def run(config):
    """Bound each fresh process and preserve failed or unfinished runs."""
    name = "-".join(
        str(config[k]) for k in ("n", "scenario", "seed", "start", "strategy")
    )
    if config.get("budget_factor", 1) != 1:
        name += f"-b{config['budget_factor']}"
    path = BASE / (name + ".json")
    if path.exists():
        return
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    try:
        result = subprocess.run(
            [sys.executable, __file__, "worker", json.dumps(config)],
            env=env,
            capture_output=True,
            text=True,
            check=True,
            timeout=300,
        )
        row = json.loads(result.stdout)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        row = dict(config=config, error=str(exc), stderr=str(exc.stderr))
    path.write_text(json.dumps(row, indent=2) + "\n")
    print(name, "failed" if row.get("error") else "finished", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    elif sys.argv[1] == "expanded":
        for scenario in ("short_internal", "unequal_gamma"):
            for start in ("bionj", "random"):
                for strategy in ("screened", "audit", "all"):
                    run(
                        dict(
                            n=12,
                            scenario=scenario,
                            seed=7,
                            start=start,
                            strategy=strategy,
                            budget_factor=3,
                        )
                    )
    elif sys.argv[1] == "stress":
        for n in (6, 12):
            if n == 6:
                run(
                    dict(
                        n=n,
                        scenario="ladder_gamma",
                        seed=29,
                        start="reference",
                        strategy="exhaustive",
                    )
                )
            for start in (
                ("bionj", "random", "saved") if n == 6 else ("bionj", "random")
            ):
                for strategy in ("screened", "audit", "all", "independent", "perturb"):
                    run(
                        dict(
                            n=n,
                            scenario="ladder_gamma",
                            seed=29,
                            start=start,
                            strategy=strategy,
                        )
                    )
    else:
        for n in (6, 12, 30):
            for scenario in ("short_internal", "unequal_gamma"):
                for seed in [7, 19] if n < 30 else [7]:
                    if n == 6:
                        run(
                            dict(
                                n=n,
                                scenario=scenario,
                                seed=seed,
                                start="reference",
                                strategy="exhaustive",
                            )
                        )
                    for start in ("bionj", "random"):
                        for strategy in (
                            "screened",
                            "audit",
                            "all",
                            "independent",
                            "perturb",
                        ):
                            run(
                                dict(
                                    n=n,
                                    scenario=scenario,
                                    seed=seed,
                                    start=start,
                                    strategy=strategy,
                                )
                            )
