"""Cache and independently score private fixed-cut liability quadrature.

Run as a module from the repository root. Numerical evaluations are individual
process tasks. The score stage reads a saved manifest and never evaluates a
model. Documentation edits do not invalidate executable-code cache identities.
"""

import argparse
import ast
import hashlib
import json
import multiprocessing
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.compare_threshold_samplers import (
    clean,
    digest,
    source_provenance,
)
from validation.pcm_inference.research.threshold._threshold_pruning import (
    VERSION,
    prune_threshold,
)
from validation.pcm_inference.run_validation import StripDocstrings, write_json
from validation.pcm_inference.threshold_move_study import generate_case

HERE = Path(__file__).resolve().parent
TOLERANCES = dict(loglik=1e-6, probability=1e-6, moment=1e-5, tail=1e-6)
MODES = {
    "quick": dict(orders=[32, 64, 128], tail_sds=[8.0, 12.0]),
    "confirmation": dict(orders=[64, 128, 256], tail_sds=[8.0, 16.0]),
}


def provenance():
    """Hash executable code, inputs and environment, excluding prose changes."""
    result = source_provenance()
    for path in (Path(__file__), HERE / "threshold_move_study.py"):
        syntax = ast.dump(StripDocstrings().visit(ast.parse(path.read_text())))
        result["source_files"][str(path.relative_to(HERE.parents[1]))] = hashlib.sha256(
            syntax.encode()
        ).hexdigest()
    result["source_sha256"] = digest(result["source_files"])
    return result


def reference_cases():
    """Load independent R rectangles with exactly matched root and cut settings."""
    fixtures = HERE / "fixtures"
    traits = pd.read_csv(fixtures / "r_threshold_traits.csv")
    posteriors = pd.read_csv(fixtures / "r_threshold_posteriors.csv")
    result = []
    for row in pd.read_csv(fixtures / "r_threshold_cases.csv").itertuples():
        tree = toytree.tree(row.newick)
        identities = {"|".join(sorted(n.get_leaf_names())): n.idx for n in tree}
        observed = [None] * tree.nnodes
        for item in traits[traits.case == row.case].itertuples():
            observed[identities[item.node]] = (
                None if item.state < 0 else int(item.state)
            )
        cuts = list(map(float, row.thresholds.split(";")))
        result.append(
            dict(
                id=row.case,
                newick=row.newick,
                labels=list(range(len(cuts) + 1)),
                observed=observed,
                truth_cuts=cuts,
                priors=dict(root_mean=row.root_mean, root_sd=row.root_sd or 2.0),
                root_fixed=row.root_mean if row.root_sd == 0 else None,
                shape="R_reference",
                ntips=tree.ntips,
                branch_units=1.0,
                reference_probability=row.probability,
                reference_posteriors=[
                    [identities[p.node], p.state, p.posterior]
                    for p in posteriors[posteriors.case == row.case].itertuples()
                    if identities[p.node] >= tree.ntips
                ],
            )
        )
    return result


def study_cases(suite, max_tips):
    """Use frozen difficult cases or fresh prespecified sizes and tree shapes."""
    if suite == "references":
        return reference_cases()
    if suite == "development":
        return json.loads((HERE / "fixtures/threshold_subtree_cases.json").read_text())
    cases = []
    for n in (64, 128, 256, 512, 1024):
        if n > max_tips:
            continue
        for shape in range(4):
            cases.append(
                generate_case(
                    f"scaling/{n}/{shape}",
                    n=n,
                    shape=shape,
                    k=3,
                    fixed=shape == 2,
                    scenario="prior",
                    seed=[20261201, n, shape],
                    units=1.0,
                )
            )
    return cases


def evaluate_task(task):
    """Persist a numerical evaluation, including any exception or unresolved fit."""
    path = Path(task["path"])
    if path.exists():
        saved = json.loads(path.read_text())
        if saved["identity"] != task["identity"]:
            raise ValueError("Cache identity mismatch.")
        return dict(id=task["case"]["id"], cached=True)
    start = time.perf_counter()
    record = dict(
        identity=task["identity"],
        case_id=task["case"]["id"],
        config=task["config"],
        error=None,
    )
    case = task["case"]
    try:
        tree = toytree.tree(case["newick"])
        model = ThresholdTreeModel(
            tree,
            pd.Series(case["observed"], name="X", dtype=float),
            len(case["labels"]),
            state_labels=case["labels"],
            thresholds=case["truth_cuts"],
            priors=case["priors"],
            root_state=case.get("root_fixed"),
        )
        fit = prune_threshold(model, **task["config"])
        # Compute scales independently on the original tree; zero durations
        # contribute exactly zero, matching contracted-node marginal variances.
        variance = np.zeros(tree.nnodes)
        variance[-1] = (
            case["priors"]["root_sd"] ** 2 if case.get("root_fixed") is None else 0.0
        )
        for node in tree.traverse("preorder"):
            if node.up is not None:
                variance[node.idx] = variance[node.up.idx] + node.dist
        index = fit.ancestral.index.to_numpy()
        scales = np.sqrt(variance[index])
        fit.diagnostics["relative_tail_passed"] = bool(
            fit.diagnostics["log_relative_tail_proxy"] <= np.log(TOLERANCES["tail"])
        )
        record.update(
            log_likelihood=fit.log_likelihood,
            diagnostics=fit.diagnostics,
            nodes=index,
            scales=np.where(scales > 0, scales, 1.0),
            probabilities=fit.ancestral.probabilities.tolist(),
            moments=fit.ancestral[["mean", "sd"]].to_numpy(),
        )
    except Exception as exc:  # A failed task remains part of the denominator.
        record["error"] = f"{type(exc).__name__}: {exc}"
    record["seconds"] = time.perf_counter() - start
    write_json(path, clean(record))
    return dict(id=case["id"], error=record["error"], cached=False)


def changes(first, second):
    """Compare saved evaluations without importing or running a numerical model."""
    if not first or not second or first.get("error") or second.get("error"):
        return dict(passed=False, loglik=None, probability=None, moment=None)
    if first["nodes"] != second["nodes"]:
        raise ValueError("Incompatible ancestral rows in saved evaluations.")
    result = dict(
        loglik=abs(first["log_likelihood"] - second["log_likelihood"]),
        probability=float(
            np.max(np.abs(np.asarray(first["probabilities"]) - second["probabilities"]))
        ),
        moment=float(
            np.max(
                np.abs(np.asarray(first["moments"]) - second["moments"])
                / np.asarray(first["scales"])[:, None]
            )
        ),
    )
    result["passed"] = all(result[k] <= TOLERANCES[k] for k in result)
    return result


def score_case(case, records, config):
    """Retain numerical failures and distinguish resolution from domain checks."""
    lookup = {(r["config"]["order"], r["config"]["tail_sd"]): r for r in records}
    orders, tails = config["orders"], config["tail_sds"]
    resolution, finals, kernel_ok = [], [], True
    for tail in tails:
        a, b = [lookup.get((order, tail)) for order in orders[-2:]]
        resolution.append(dict(tail_sd=tail, **changes(a, b)))
        finals.append(b)
        kernel_ok &= bool(
            b
            and not b.get("error")
            and b["diagnostics"]["max_kernel_mass_error"] is not None
            and b["diagnostics"]["max_kernel_mass_error"] <= TOLERANCES["loglik"]
            and not b["diagnostics"]["evidence_exceeds_one"]
            and b["diagnostics"]["max_normalization_residual"] is not None
            and b["diagnostics"]["max_normalization_residual"] <= 1e-10
        )
    domain = changes(finals[-2], finals[-1])
    final = finals[-1]
    tail_ok = bool(
        final
        and not final.get("error")
        and final["diagnostics"]["relative_tail_passed"]
    )
    complete = all(r.get("error") != "missing evaluation" for r in records)
    summary = dict(
        complete=complete,
        id=case["id"],
        ntips=case["ntips"],
        shape=case["shape"],
        evaluations=len(records),
        errors=sum(bool(r.get("error")) for r in records),
        seconds=sum(r.get("seconds", 0) for r in records),
        resolution=resolution,
        domain_change=domain,
        kernel_checks_passed=kernel_ok,
        relative_tail_passed=tail_ok,
        stable=complete
        and all(r["passed"] for r in resolution)
        and domain["passed"]
        and kernel_ok
        and tail_ok,
    )
    if final and not final.get("error"):
        summary.update(
            log_likelihood=final["log_likelihood"],
            final_seconds=final["seconds"],
            diagnostics=final["diagnostics"],
        )
        if "reference_probability" in case:
            evidence_error = abs(
                np.exp(final["log_likelihood"]) - case["reference_probability"]
            )
            rows = dict(zip(final["nodes"], final["probabilities"]))
            posterior_error = max(
                abs(rows[n][k] - p) for n, k, p in case["reference_posteriors"]
            )
            summary.update(
                reference_evidence_error=evidence_error,
                reference_posterior_error=posterior_error,
                reference_passed=evidence_error <= 2e-9 and posterior_error <= 2e-7,
            )
    return summary


def score_manifest(manifest_path, output):
    """Rescore the saved task set; missing tasks explicitly fail completion."""
    manifest = json.loads(Path(manifest_path).read_text())
    records = {}
    for task in manifest["tasks"]:
        path = Path(task["path"])
        if path.exists():
            record = json.loads(path.read_text())
            if record["identity"] != task["identity"]:
                raise ValueError("Cache identity mismatch during scoring.")
        else:
            record = dict(error="missing evaluation", config=task["config"])
        records.setdefault(task["case"]["id"], []).append(record)
    cases = [
        score_case(c, records[c["id"]], manifest["config"]) for c in manifest["cases"]
    ]
    report = dict(
        version=VERSION,
        suite=manifest["suite"],
        mode=manifest["mode"],
        conditioning="Fixed generating/reference cutpoints; not free-cut MCMC.",
        config=manifest["config"],
        tolerances=TOLERANCES,
        provenance={
            k: v for k, v in manifest["provenance"].items() if k != "source_files"
        },
        cases=cases,
        summary=dict(
            cases=len(cases),
            complete=sum(c["complete"] for c in cases),
            stable=sum(c["stable"] for c in cases),
            failed_evaluations=sum(c["errors"] for c in cases),
            evaluation_seconds=sum(c["seconds"] for c in cases),
        ),
    )
    write_json(output, report)
    return report


def main():
    """Run independent process tasks or score an existing frozen manifest."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("evaluate", "score", "all"), default="all")
    parser.add_argument(
        "--suite",
        choices=("references", "development", "scaling"),
        default="references",
    )
    parser.add_argument("--mode", choices=tuple(MODES), default="quick")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument(
        "--orders",
        type=int,
        nargs="+",
        help="Explicit increasing orders for a diagnostic refinement.",
    )
    parser.add_argument(
        "--tail-sds",
        type=float,
        nargs="+",
        help="Explicit increasing prior-domain half widths.",
    )
    parser.add_argument(
        "--max-tips", type=int, choices=(64, 128, 256, 512, 1024), default=1024
    )
    parser.add_argument(
        "--cache", type=Path, default=HERE / "cache-v1-threshold-pruning"
    )
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.stage != "score":
        if args.workers < 1:
            parser.error("workers must be positive")
        config = dict(
            orders=args.orders or MODES[args.mode]["orders"],
            tail_sds=args.tail_sds or MODES[args.mode]["tail_sds"],
        )
        for key, lower in (("orders", 4), ("tail_sds", 0)):
            values = config[key]
            if (
                len(values) < 2
                or any(not np.isfinite(v) or v < lower for v in values)
                or key == "tail_sds"
                and values[0] == 0
                or any(b <= a for a, b in zip(values, values[1:]))
            ):
                parser.error(f"{key} needs at least two valid increasing values")
        cases = study_cases(args.suite, args.max_tips)
        source = provenance()
        tasks = []
        for case in cases:
            for tail in config["tail_sds"]:
                for order in config["orders"]:
                    controls = dict(
                        order=order, tail_sd=tail, block_size=128, max_points=4096
                    )
                    identity = digest(dict(case=case, controls=controls, source=source))
                    tasks.append(
                        dict(
                            identity=identity,
                            case=case,
                            config=controls,
                            path=str((args.cache / f"{identity}.json").resolve()),
                        )
                    )
        manifest = dict(
            suite=args.suite,
            mode=args.mode,
            config=config,
            cases=cases,
            tasks=tasks,
            provenance=source,
        )
        write_json(args.manifest, manifest)
        with ProcessPoolExecutor(
            max_workers=args.workers, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            futures = [pool.submit(evaluate_task, t) for t in tasks]
            for count, future in enumerate(as_completed(futures), 1):
                print(count, "/", len(tasks), future.result(), flush=True)
    if args.stage != "evaluate":
        report = score_manifest(args.manifest, args.output)
        print(json.dumps(report["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
