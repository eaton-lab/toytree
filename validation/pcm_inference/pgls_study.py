"""Independent PGLS recovery audit. Run from repository root as a module.

No production simulator is used. Each scenario has its own output; failures
remain in the denominator. Seeds depend only on scenario/replicate indices.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

import toytree


def covariance(tree):
    """Independent path-incidence covariance from descendant membership."""
    V = np.zeros((tree.ntips, tree.ntips))
    for node in tree:
        if node.is_root():
            continue
        ids = [tip.idx for tip in node.iter_leaves()]
        V[np.ix_(ids, ids)] += node.dist
    return V / tree.treenode.height


def run(job):
    """Fit both covariance treatments to one independent simulated dataset."""
    scenario, rep = job
    n, structured, slope, error = scenario
    seed = (
        710000
        + n * 1000
        + structured * 10000
        + int(slope * 1000)
        + int(error * 10000)
        + rep
    )
    rng = np.random.default_rng(seed)
    tree = toytree.rtree.unittree(n, seed=rep + 100)
    V = covariance(tree)
    lam = 0.6
    x = np.linalg.cholesky(V) @ rng.normal(size=n) if structured else rng.normal(size=n)
    x = (x - x.mean()) / x.std()
    se = np.linspace(0.02, error, n) if error else np.zeros(n)
    C = 0.5 * (lam * V + (1 - lam) * np.diag(np.diag(V))) + np.diag(se**2)
    truth = np.array([0.3, slope])
    y = truth[0] + truth[1] * x + np.linalg.cholesky(C) @ rng.normal(size=n)
    data = pd.DataFrame({"x": x, "y": y}, index=tree.get_tip_labels())
    out = []
    for mode in ["fixed", "estimated"]:
        record = dict(
            n=n,
            structured=structured,
            slope=slope,
            error=error,
            rep=rep,
            mode=mode,
            seed=seed,
        )
        try:
            fit = tree.pcm.pgls(
                "y~x",
                data,
                lambda_=0.6 if mode == "fixed" else None,
                y_stderr=pd.Series(se, index=data.index),
            )
            ci = fit.conf_int()
            delta = fit.params.to_numpy() - truth
            record.update(
                success=True,
                bias=delta.tolist(),
                covered=((ci.lower <= truth) & (truth <= ci.upper)).tolist(),
                normal_covered=(abs(delta) <= norm.ppf(0.975) * fit.bse).tolist(),
                lambda_=fit.lambda_,
                boundary=fit.diagnostics["lambda_at_boundary"],
            )
        except Exception as exc:
            record.update(success=False, failure=str(exc))
        out.append(record)
    return out


def main():
    """Execute the predefined scenarios and write all outcomes and summaries."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicates", type=int, default=500)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    scenarios = [
        (32, 0, 0.8, 0),
        (32, 1, 0.8, 0),
        (64, 1, 0.8, 0),
        (32, 1, 0, 0),
        (32, 1, 0.8, 0.3),
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        records = [
            r
            for group in pool.map(
                run, [(s, i) for s in scenarios for i in range(args.replicates)]
            )
            for r in group
        ]
    summary = []
    for s in scenarios:
        for mode in ["fixed", "estimated"]:
            rows = [
                r
                for r in records
                if (r["n"], r["structured"], r["slope"], r["error"]) == s
                and r["mode"] == mode
            ]
            good = [r for r in rows if r["success"]]
            coverage = np.mean([r["covered"] for r in good], axis=0)
            summary.append(
                dict(
                    scenario=s,
                    mode=mode,
                    requested=len(rows),
                    success=len(good),
                    bias=np.mean([r["bias"] for r in good], axis=0).tolist(),
                    coverage=coverage.tolist(),
                    coverage_mcse=np.sqrt(
                        coverage * (1 - coverage) / len(good)
                    ).tolist(),
                    normal_coverage=np.mean(
                        [r["normal_covered"] for r in good], axis=0
                    ).tolist(),
                    boundary_fraction=np.mean([r["boundary"] for r in good]),
                )
            )
    p = Path("validation/pcm_inference/results-pgls-study.json")
    p.write_text(
        json.dumps(
            dict(
                seed_policy="710000 + scenario offsets + replicate",
                summary=summary,
                records=records,
            ),
            indent=2,
        )
        + "\n"
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
