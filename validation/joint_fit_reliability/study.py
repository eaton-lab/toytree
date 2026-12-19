"""Reproduce failures, fit held-out cases, and benchmark checked joint fits."""

import importlib.util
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
from toytree.infer.src.likelihood import sequence_tree as fitter

BASE = Path(__file__).parent


def install_reference(diagnose=False):
    """Load the frozen implementation; optionally classify its actual rejections."""
    spec = importlib.util.spec_from_file_location(
        "joint_reference", BASE / "reference.py"
    )
    ref = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, ref)
    records = []

    def capture(d):
        ids = np.flatnonzero(d["interior"])
        delta = np.abs(d["independent"] - d["gradient"])
        idx = int(ids[np.argmax(delta[ids])]) if len(ids) else 0
        reasons = []
        if (
            not np.isfinite(d["gradient"]).all()
            or not np.isfinite(d["independent"]).all()
        ):
            reasons.append("nonfinite_derivative")
        if max(delta[ids], default=0) > d["check"]:
            reasons.append("derivative_disagreement")
        if d["violation"] > d["check"]:
            reasons.append("projected_gradient_violation")
        if d["improvement"] > 1e-9:
            reasons.append("improving_feasible_perturbation")
        if d["value"] > d["initial"] + 1e-9:
            reasons.append("worse_than_input")
        if all(d["flat"][: d["ngroups"]]):
            reasons.append("all_branch_lengths_flat")
        records.append(
            dict(
                reasons=reasons,
                coordinate=idx,
                value=float(d["fit"].x[idx]),
                derivative_error=float(max(delta[ids], default=0)),
                analytic=float(d["gradient"][idx]),
                numeric=float(d["independent"][idx]),
                projected_gradient=d["violation"],
                improvement=d["improvement"],
                tolerance=d["check"],
            )
        )

    if diagnose:
        source = (BASE / "reference.py").read_text()
        needle = '            failures.append(\n                "independent derivative'
        assert source.count(needle) == 1
        source = source.replace(needle, "            capture(locals())\n" + needle)
        ref.__dict__["capture"] = capture
        exec(compile(source, str(BASE / "reference.py"), "exec"), ref.__dict__)

    def wrapper(*args, **kwargs):
        kwargs.pop("coordinate_names", None)
        records.clear()
        try:
            result = ref.joint_fit(*args, **kwargs)
            return result
        except toytree.utils.ToytreeError as exc:
            exc.diagnostics = dict(legacy_failures=list(records))
            raise

    fitter.joint_fit = wrapper
    return records


def data(n, seed=17, shape="balanced", sites=500, gamma=False, wrong=True):
    """Reproduce named simulations and known/random starting topologies."""
    make = toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree
    truth = make(n, treeheight=0.4).unroot()
    generating = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    rates = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    aln = truth.pcm.simulate_sequence_alignment(
        sites, model=generating, rate_mixture=rates, seed=seed, return_type="alignment"
    )
    start = (
        toytree.rtree.random_topology(n, names=aln.names, seed=seed + 100).unroot()
        if wrong
        else truth.copy()
    )
    for node in start[:-1]:
        node._dist = 0.1
    start._update()
    options = dict(
        model=toytree.infer.NucleotideModel(
            "HKY85", kappa=2, base_frequencies=[0.25] * 4
        ),
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
        fit_alpha=gamma,
        rate_mixture=(
            toytree.infer.SiteRateMixture.discrete_gamma(1.5, 4) if gamma else None
        ),
    )
    return start, aln, options


def summarize(fit, aln):
    """Independently rescore every accepted fit and retain concise diagnostics."""
    score = toytree.infer.sequence_tree_loglikelihood(
        fit["tree"], aln, model=fit["fitted_model"], rate_mixture=fit["rate_mixture"]
    )
    assert abs(score - fit["log_likelihood"]) < 1e-7
    solver = fit["solver"]
    verification = solver.get("verification", {})
    rows = verification.get("coordinates", [])
    return dict(
        log_likelihood=score,
        topology=fit["tree"].get_topology_id(),
        tree=fit["tree"].write(dist_formatter="%.17g"),
        projected_gradient=solver["projected_gradient"],
        evaluations=solver["total_likelihood_evaluations"],
        verification_evaluations=verification.get("objective_evaluations"),
        verification_passed=verification.get("passed"),
        max_derivative_error=max((r["discrepancy"] for r in rows), default=None),
        failed_starts=solver["failed_starts"],
    )


def worker(config):
    """Run one case in a fresh single-threaded process."""
    task = config["task"]
    legacy = config.get("implementation") == "legacy"
    if legacy:
        install_reference(diagnose=task != "benchmark")
    start, aln, options = data(
        config.get("n", 30),
        seed=config.get("seed", 17),
        shape=config.get("shape", "balanced"),
        sites=config.get("sites", 500),
        gamma=config.get("gamma", False),
        wrong=config.get("wrong", True),
    )
    before_tree, before_aln = start.write(), aln.to_dict()
    begin = time.perf_counter()
    row = dict(config=config)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if task == "endpoint":
                result = toytree.infer.search_sequence_tree_joint(
                    start,
                    aln,
                    max_cycles=20,
                    max_rounds=2,
                    max_evaluations=1500,
                    max_refits=200,
                    verify_neighbors=True,
                    **options,
                )
                row.update(
                    stop=result["stop_reason"],
                    errors=result["errors"],
                    failure_diagnostics=result["failure_diagnostics"],
                    tree=result["tree"].write(dist_formatter="%.17g"),
                    frequencies=result["fitted_model"].base_frequencies.tolist(),
                    kappa=float(result["fitted_model"].exchangeabilities[1]),
                    log_likelihood=result["log_likelihood"],
                )
            elif task == "neighbors":
                endpoint = json.loads((BASE / "endpoint-legacy.json").read_text())
                start = toytree.tree(endpoint["tree"])
                options["model"] = toytree.infer.NucleotideModel(
                    "HKY85",
                    kappa=endpoint["kappa"],
                    base_frequencies=endpoint["frequencies"],
                )
                trees = list(toytree.mod.iter_nni_n(start, order="sorted"))
                rows = []
                for i in range(config["first"], min(config["first"] + 9, len(trees))):
                    item = dict(neighbor=i, topology=trees[i].get_topology_id())
                    t0 = time.perf_counter()
                    try:
                        fit = toytree.infer.fit_sequence_tree(trees[i], aln, **options)
                        item.update(summarize(fit, aln))
                    except toytree.utils.ToytreeError as exc:
                        item.update(
                            error=str(exc),
                            diagnostics=getattr(exc, "diagnostics", None),
                        )
                    item["seconds"] = time.perf_counter() - t0
                    rows.append(item)
                row["neighbors"] = rows
            else:
                fit = toytree.infer.fit_sequence_tree(start, aln, **options)
                row.update(summarize(fit, aln))
            assert aln.to_dict() == before_aln
            if task != "neighbors":
                assert start.write() == before_tree
        except toytree.utils.ToytreeError as exc:
            row.update(error=str(exc), diagnostics=getattr(exc, "diagnostics", None))
    row.update(
        seconds=time.perf_counter() - begin,
        peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
        warnings=list(dict.fromkeys(str(w.message) for w in caught)),
    )
    return row


def run(name, config):
    """Preserve all outcomes, including timeouts, and resume completed cases."""
    path = BASE / (name + ".json")
    if path.exists():
        return
    env = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    try:
        proc = subprocess.run(
            [sys.executable, __file__, "worker", json.dumps(config)],
            env=env,
            capture_output=True,
            text=True,
            check=True,
            timeout=300,
        )
        row = json.loads(proc.stdout)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        row = dict(config=config, error=str(exc), stderr=str(exc.stderr))
    path.write_text(json.dumps(row, indent=2))
    print(name, row.get("error", row.get("stop", "finished")), flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    else:
        phase = sys.argv[1] if len(sys.argv) > 1 else "recovery"
        (BASE / "environment.json").write_text(
            json.dumps(
                dict(
                    python=platform.python_version(),
                    numpy=np.__version__,
                    scipy=scipy.__version__,
                    platform=platform.platform(),
                    threads=1,
                    timeout=300,
                ),
                indent=2,
            )
        )
        if phase == "recovery":
            run("endpoint-legacy", dict(task="endpoint", implementation="legacy", n=30))
            for implementation in ("legacy", "current"):
                run(
                    "initial60-" + implementation,
                    dict(task="fit", implementation=implementation, n=60),
                )
                for first in range(0, 54, 9):
                    run(
                        f"neighbors-{implementation}-{first}",
                        dict(
                            task="neighbors",
                            implementation=implementation,
                            n=30,
                            first=first,
                        ),
                    )
        elif phase == "broad":
            for n in (30, 60, 100):
                for shape in ("balanced", "ladder"):
                    for wrong in (False, True):
                        run(
                            f"broad-{n}-{shape}-{int(wrong)}",
                            dict(
                                task="fit",
                                n=n,
                                shape=shape,
                                wrong=wrong,
                                sites=500 if shape == "balanced" else 2000,
                                gamma=shape == "ladder",
                                seed=29 if shape == "ladder" else 17,
                            ),
                        )
        elif phase == "benchmark":
            for n in (30, 100):
                for gamma in (False, True):
                    for implementation in ("legacy", "current"):
                        for repetition in range(4):
                            run(
                                f"benchmark-{n}-{int(gamma)}-{implementation}-{repetition}",
                                dict(
                                    task="benchmark",
                                    n=n,
                                    gamma=gamma,
                                    wrong=False,
                                    implementation=implementation,
                                    repetition=repetition,
                                ),
                            )
