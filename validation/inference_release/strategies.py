"""Fresh held-out comparisons after final-budget and sampling improvements."""

import json
import time
import warnings
from pathlib import Path

import toytree

BASE = Path(__file__).resolve().parent
rows = []
for n in (6, 12):
    for seed in (202621, 202623):
        truth = toytree.rtree.baltree(n, treeheight=0.3).unroot()
        for node in truth[truth.ntips : -1]:
            node._dist *= 0.1
        truth._update()
        data = truth.pcm.simulate_sequence_alignment(
            300, seed=seed, return_type="alignment"
        )
        start = toytree.rtree.random_topology(
            n, names=data.names, seed=seed + 10
        ).unroot()
        for node in start[:-1]:
            node._dist = 0.1
        start._update()
        for strategy in ("single", "fixed", "adaptive"):
            begin = time.perf_counter()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    options = dict(
                        max_evaluations=120,
                        max_refits=50,
                        max_rounds=30,
                        verify_neighbors=True,
                        full=True,
                    )
                    if strategy == "single":
                        result = toytree.infer.search_sequence_tree(
                            start, data, **options
                        )
                        complete = result["search_complete"]
                    else:
                        if strategy == "fixed":
                            options.update(
                                max_evaluations_per_attempt=40,
                                max_refits_per_attempt=16,
                            )
                        result = toytree.infer.search_sequence_tree_perturb(
                            start,
                            data,
                            allocation=strategy,
                            n_perturbations=2,
                            seed=seed + 20,
                            **options,
                        )
                        complete = result["complete"]
                    score = toytree.infer.sequence_tree_loglikelihood(
                        result["tree"], data
                    )
                    assert abs(score - result["log_likelihood"]) < 1e-7
                    row = dict(
                        n=n,
                        seed=seed,
                        strategy=strategy,
                        score=score,
                        complete=complete,
                        stop=result["stop_reason"],
                        proposals=result["proposals"],
                        full_refits=result["full_refits"],
                        rf=toytree.distance.get_treedist_rf(
                            truth, result["tree"], normalize=True
                        ),
                    )
                except Exception as exc:
                    row = dict(n=n, seed=seed, strategy=strategy, error=str(exc))
            row.update(
                seconds=time.perf_counter() - begin,
                warnings=[str(w.message) for w in caught],
            )
            rows.append(row)
            (BASE / "strategies.json").write_text(json.dumps(rows, indent=2))
            print(n, seed, strategy, row.get("stop", row.get("error")), flush=True)
