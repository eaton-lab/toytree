"""Fresh-process benchmarks; python benchmark.py --output results.json."""

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def worker(case, implementation):
    """Warm up, time one deterministic case, and report whole-process peak RSS."""
    import hashlib
    import resource
    import warnings

    import numpy as np
    import scipy
    from baseline import load

    import toytree
    from toytree.infer.src.distance.sequence_distance import _alignment

    warnings.simplefilter("ignore")
    funcs = (
        load()
        if implementation == "baseline"
        else dict(
            workflow=toytree.infer.infer_distance_tree,
            nj=toytree.infer.matrix_to_nj,
            bionj=toytree.infer.matrix_to_bionj,
            upgma=toytree.infer.matrix_to_upgma,
            distance=toytree.infer.sequence_distance_matrix,
            ml=toytree.infer.sequence_distance_matrix_ml,
            bootstrap=toytree.infer.bootstrap_distance_tree,
            fit=toytree.infer.fit_distance_tree,
            diagnostics=toytree.infer.distance_tree_diagnostics,
            encoding=_alignment,
        )
    )
    n, sites = case["n"], case.get("sites", 100)
    tree = (
        toytree.rtree.imbtree(n, treeheight=0.1)
        if case.get("shape") == "unbalanced"
        else toytree.rtree.unittree(n, treeheight=0.1, seed=41)
    )
    matrix = tree.distance.get_tip_distance_matrix(df=True)
    rng = np.random.default_rng(41)
    ancestor = rng.integers(0, 4, sites, dtype=np.int8)
    codes = np.tile(ancestor, (n, 1))
    change = rng.random((n, sites)) < 0.05
    codes[change] = (codes[change] + 1) % 4
    alignment = toytree.Alignment(
        np.array(list(b"ACGT"), dtype=np.uint8)[codes].view("S1"),
        names=tree.get_tip_labels(),
    )
    stage = case["stage"]
    # Detect unsupported deep-copy depth before spending time solving a fit
    # that cannot return a tree. This is outside the measured region.
    if stage == "fit" and case.get("shape") == "unbalanced" and n >= 500:
        tree.copy()
    small = toytree.tree("(a:.1,b:.1,c:.1);")
    funcs["nj"](small.distance.get_tip_distance_matrix(df=True))
    funcs["distance"](
        alignment.select_taxa(alignment.names[:3]).select_sites(slice(0, 50)), model="p"
    )

    def run():
        if stage in ("nj", "bionj", "upgma"):
            return funcs[stage](matrix)
        if stage == "encoding":
            return funcs[stage](alignment)
        if stage in ("distance", "ml"):
            return funcs[stage](alignment, model="JC69")
        if stage == "workflow":
            return funcs[stage](
                alignment, nreplicates=100, seed=17, on_failure="report", full=True
            )
        if stage == "bootstrap":
            return funcs[stage](
                alignment,
                nreplicates=case.get("replicates", 100),
                distance_method=case.get("distance_method", "correction"),
                distance_kwargs={"model": "JC69"},
                seed=17,
                on_failure="report",
            )
        if stage in ("fit", "diagnostics"):
            return funcs[stage](tree, matrix)
        if stage == "likelihood_fit":
            return toytree.infer.fit_sequence_tree(tree, alignment, full=True)

    start = time.perf_counter()
    result = run()
    seconds = time.perf_counter() - start
    peak_bytes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    metrics = {}
    if hasattr(result, "ntips"):
        metrics = dict(ntips=result.ntips, length_sum=sum(node.dist for node in result))
    elif isinstance(result, dict):
        if "tree" in result:
            metrics["topology_id"] = result["tree"].get_topology_id()
            metrics["length_sum"] = sum(node.dist for node in result["tree"])
        if "diagnostics" in result:
            metrics["rmse"] = result["diagnostics"]["rmse"]
        bootstrap = result.get("bootstrap") or result
        if "trees" in bootstrap:
            topologies = "".join(tree.get_topology_id() for tree in bootstrap["trees"])
            metrics["topologies_sha256"] = hashlib.sha256(
                topologies.encode()
            ).hexdigest()
            metrics["negative_edge_count"] = int(
                bootstrap["replicates"]["negative_edges"].sum()
            )
            metrics["n_successful"] = bootstrap["n_successful"]
            metrics["n_failed"] = bootstrap["n_failed"]
        for key in ["n_successful", "n_failed", "rmse", "log_likelihood"]:
            if key in result:
                metrics[key] = result[key]
    elif hasattr(result, "to_numpy"):
        metrics = dict(distance_sum=float(result.to_numpy().sum()))
    return dict(
        seconds=seconds,
        peak_bytes=peak_bytes,
        metrics=metrics,
        numpy=np.__version__,
        scipy=scipy.__version__,
        python=sys.version.split()[0],
    )


def cases():
    """Return the agreed grid, plus larger and likelihood checks."""
    result = []
    for stage in ["nj", "bionj", "upgma"]:
        result += [dict(stage=stage, n=n) for n in [30, 100, 300, 500, 1000]]
    for stage in ["encoding", "distance"]:
        result += [
            dict(stage=stage, n=n, sites=s)
            for n in [100, 300, 500]
            for s in [1000, 10000]
        ]
        result += [dict(stage=stage, n=100, sites=100000)]
    for stage in ["fit", "diagnostics"]:
        result += [
            dict(stage=stage, n=n, shape=shape)
            for n in [30, 100, 300, 500]
            for shape in ["balanced", "unbalanced"]
        ]
    result += [dict(stage="bootstrap", n=n, sites=2000) for n in [100, 300]]
    result += [
        dict(
            stage="bootstrap",
            n=15,
            sites=500,
            replicates=10,
            distance_method="likelihood",
        )
    ]
    result += [dict(stage="workflow", n=n, sites=2000) for n in [100, 300]]
    result += [dict(stage="likelihood_fit", n=n, sites=500) for n in [30, 100]]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--worker")
    p.add_argument("--implementation")
    p.add_argument("--output", default="results.json")
    p.add_argument("--stages", nargs="*")
    p.add_argument("--sizes", nargs="*", type=int)
    args = p.parse_args()
    if args.worker:
        try:
            print(json.dumps(worker(json.loads(args.worker), args.implementation)))
        except Exception as exc:
            print(json.dumps(dict(error=type(exc).__name__ + ": " + str(exc))))
    else:
        output = Path(args.output)
        rows = json.loads(output.read_text()) if output.exists() else []
        for case in cases():
            if args.stages and case["stage"] not in args.stages:
                continue
            if args.sizes and case["n"] not in args.sizes:
                continue
            for impl in ["baseline", "optimized"]:
                for repeat in range(3):
                    if any(
                        r["case"] == case
                        and r["implementation"] == impl
                        and r["repeat"] == repeat
                        for r in rows
                    ):
                        continue
                    env = dict(
                        os.environ,
                        OPENBLAS_NUM_THREADS="1",
                        OMP_NUM_THREADS="1",
                        MKL_NUM_THREADS="1",
                    )
                    command = [
                        sys.executable,
                        __file__,
                        "--worker",
                        json.dumps(case),
                        "--implementation",
                        impl,
                    ]
                    try:
                        proc = subprocess.run(
                            command,
                            capture_output=True,
                            text=True,
                            timeout=300,
                            env=env,
                        )
                        data = (
                            json.loads(proc.stdout.splitlines()[-1])
                            if proc.stdout.strip()
                            else dict(error=proc.stderr[-1000:])
                        )
                    except subprocess.TimeoutExpired:
                        data = dict(timeout_seconds=300)
                    rows.append(
                        dict(case=case, implementation=impl, repeat=repeat, **data)
                    )
                    output.write_text(json.dumps(rows, indent=2) + "\n")
                    print(
                        case,
                        impl,
                        repeat,
                        data.get("seconds", data.get("error", "timeout")),
                        flush=True,
                    )
