"""Compare retained sessions with one-shot sessions and the public search."""

import importlib.util
import json
import platform
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree
from toytree.infer.src.search._sequence_resume import SearchSession

BASE = Path(__file__).parent
spec = importlib.util.spec_from_file_location(
    "recovery", BASE.parent / "search_recovery/study.py"
)
prior = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, prior)
records = []
for n in (6, 12, 30):
    for scenario, seed in [("short_internal", 53), ("unequal_gamma", 41)]:
        _, alignment, mixture, starts = prior.data(n, scenario, seed)
        tree = starts["random"]
        case = dict(n=n, scenario=scenario, seed=seed, runs={})
        for mode in ("single", "chunked", "public"):
            begin = time.perf_counter()
            opts = dict(rate_mixture=mixture, verify_neighbors=True)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if mode == "public":
                    result = toytree.infer.search_sequence_tree(
                        tree,
                        alignment,
                        max_evaluations=60,
                        max_refits=20,
                        max_rounds=3,
                        full=True,
                        **opts,
                    )
                    chunks = [result]
                else:
                    session = SearchSession(tree, alignment, **opts)
                    chunks = []
                    used = dict(proposals=0, full_refits=0, rounds=0)
                    for _ in range(100):
                        result = session.advance(
                            max_evaluations=min(
                                3 if mode == "chunked" else 60, 60 - used["proposals"]
                            ),
                            max_refits=min(
                                2 if mode == "chunked" else 20, 20 - used["full_refits"]
                            ),
                            max_rounds=min(
                                1 if mode == "chunked" else 3, 3 - used["rounds"]
                            ),
                        )
                        chunks.append(result)
                        for key in used:
                            used[key] += result[key]
                        reason = result["stop_reason"]
                        if reason not in (
                            "max_evaluations",
                            "max_refits",
                            "max_rounds",
                        ):
                            break
                        if (
                            (reason == "max_evaluations" and used["proposals"] == 60)
                            or (reason == "max_refits" and used["full_refits"] == 20)
                            or (reason == "max_rounds" and used["rounds"] == 3)
                        ):
                            break
                    else:
                        raise AssertionError("Failed to terminate")
                    session.close()
            actual = toytree.infer.sequence_tree_loglikelihood(
                result["tree"], alignment, rate_mixture=mixture
            )
            assert abs(actual - result["log_likelihood"]) < 1e-7
            case["runs"][mode] = dict(
                score=actual,
                topology=result["tree"].get_topology_id(),
                seconds=time.perf_counter() - begin,
                chunks=len(chunks),
                proposals=sum(c["proposals"] for c in chunks),
                full_refits=sum(c["full_refits"] for c in chunks),
                stop=result["stop_reason"],
                history=result["history"].to_json(orient="records"),
            )
        a, b = case["runs"]["single"], case["runs"]["chunked"]
        for key in ("score", "topology", "proposals", "full_refits", "stop", "history"):
            assert a[key] == b[key], (n, scenario, key)
        records.append(case)
        (BASE / "results.json").write_text(json.dumps(records, indent=2))
        print(n, scenario, "identical continuation", flush=True)
(BASE / "environment.json").write_text(
    json.dumps(
        dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            threads=1,
            repetitions=1,
            timing="diagnostic, not a benchmark",
        ),
        indent=2,
    )
)
