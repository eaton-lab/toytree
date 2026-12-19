"""Reproducible recovery and runtime study; failures are retained."""

import json
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree
from toytree.infer import NucleotideModel, fit_sequence_tree
from toytree.pcm import simulate_sequence_alignment

HERE = Path(__file__).resolve().parent


def run():
    """Fit three fixed models at two alignment lengths and benchmark larger trees."""
    rows = []
    for name, options in [
        ("JC69", {}),
        ("HKY85", dict(base_frequencies=[0.4, 0.1, 0.2, 0.3], kappa=3)),
        (
            "GTR",
            dict(
                base_frequencies=[0.4, 0.1, 0.2, 0.3],
                exchangeabilities=[1, 2, 3, 4, 5, 6],
            ),
        ),
    ]:
        model = NucleotideModel(name, **options)
        for nsites in [300, 3000]:
            for replicate in range(8):
                truth = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
                alignment = simulate_sequence_alignment(
                    truth, nsites, model=model, seed=400 + replicate
                )
                start = truth.copy()
                for n in start[:-1]:
                    n._dist = 0.2
                start._update()
                t = time.perf_counter()
                row = dict(model=name, nsites=nsites, replicate=replicate)
                with warnings.catch_warnings(record=True) as caught:
                    try:
                        fit = fit_sequence_tree(
                            start, alignment, model=model, full=True
                        )
                        estimates = np.array([n.dist for n in fit["tree"][:-1]])
                        target = np.array([n.dist for n in truth[:-1]])
                        row.update(
                            success=True,
                            rmse=float(np.sqrt(np.mean((estimates - target) ** 2))),
                            log_likelihood=fit["log_likelihood"],
                            improvement=fit["log_likelihood"]
                            - fit["initial_log_likelihood"],
                            iterations=fit["solver"]["iterations"],
                        )
                    except Exception as exc:
                        row.update(success=False, error=str(exc))
                    row["warnings"] = [str(w.message) for w in caught]
                row["seconds"] = time.perf_counter() - t
                rows.append(row)
    benchmarks = []
    for ntips in [10, 30, 60, 100]:
        tree = toytree.rtree.unittree(ntips, treeheight=0.3, seed=8).unroot()
        alignment = simulate_sequence_alignment(tree, 500, seed=55)
        t = time.perf_counter()
        row = dict(ntips=ntips, nsites=500)
        with warnings.catch_warnings(record=True) as caught:
            try:
                result = fit_sequence_tree(tree, alignment, full=True)
                row.update(
                    success=True,
                    iterations=result["solver"]["iterations"],
                    projected_gradient=result["solver"]["projected_gradient"],
                    log_likelihood=result["log_likelihood"],
                )
            except Exception as exc:
                row.update(success=False, error=str(exc))
            row["warnings"] = [str(w.message) for w in caught]
        row["seconds"] = time.perf_counter() - t
        benchmarks.append(row)
    (HERE / "study.json").write_text(
        json.dumps(
            dict(
                numpy=np.__version__,
                scipy=scipy.__version__,
                recovery=rows,
                benchmarks=benchmarks,
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    run()
