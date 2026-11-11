"""Reproduce bounded second-pass comparisons."""

import json
import warnings
from pathlib import Path

from study import make_sources

import toytree


def run():
    """Compare search variants under equal five-second ceilings."""
    methods = {
        "random_nni": dict(
            start_method="random", ratchet_iterations=0, spr_candidates=0
        ),
        "guided_nni": dict(ratchet_iterations=0, spr_candidates=0),
        "ratchet_spr": {},
    }
    rows = []
    for ntips in (30, 60, 100, 200):
        sources = make_sources(ntips, 52)
        for method, kwargs in methods.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                fit = toytree.infer.mrp_supertree(
                    sources,
                    seed=13,
                    nstarts=3,
                    max_evaluations=100000,
                    max_time=5,
                    full=True,
                    **kwargs,
                )
            row = dict(
                ntips=ntips,
                method=method,
                score=fit["score"],
                seconds=fit["elapsed_seconds"],
                evaluations=fit["evaluations"],
                completed=fit["completed_starts"],
                stop=fit["stopping_reason"],
            )
            rows.append(row)
            print(row, flush=True)
    Path(__file__).with_name("second_pass_results.json").write_text(
        json.dumps(rows, indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
