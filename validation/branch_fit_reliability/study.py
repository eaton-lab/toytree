"""Compare bounded refinement with the frozen preceding branch fitter."""

import importlib.util
import json
import platform
import time
import warnings
from pathlib import Path

import numpy as np
import scipy

import toytree
from toytree.infer.src.search import sequence_search
from toytree.infer.src.likelihood import sequence_tree

BASE = Path(__file__).parent


def load(name, path):
    """Load a frozen reference with its package-relative imports intact."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, module)
    return module


def main():
    """Save every repeated initial-fit outcome, including failures."""
    prior = load("recovery", BASE.parent / "search_recovery/study.py")
    old = load(
        "toytree.infer.src._reference_branch_fit", BASE / "reference_sequence_tree.py"
    )
    records = []
    for n in (6, 12, 30):
        for scenario in ("short_internal", "unequal_gamma"):
            for seed in (41, 53):
                _, aln, mix, starts = prior.data(n, scenario, seed)
                for start, tree in starts.items():
                    for version, fitter in [
                        ("before", old.fit_sequence_tree),
                        ("after", sequence_tree.fit_sequence_tree),
                    ]:
                        sequence_search.fit_sequence_tree = fitter
                        for rep in range(3):
                            row = dict(
                                n=n,
                                scenario=scenario,
                                seed=seed,
                                start=start,
                                version=version,
                                repetition=rep,
                            )
                            begin = time.perf_counter()
                            with warnings.catch_warnings():
                                warnings.simplefilter("ignore")
                                try:
                                    result = sequence_search.search_sequence_tree(
                                        tree,
                                        aln,
                                        rate_mixture=mix,
                                        max_rounds=0,
                                        full=True,
                                    )["best_fit"]
                                    row.update(
                                        score=result["log_likelihood"],
                                        solver=result["solver"],
                                    )
                                except toytree.utils.ToytreeError as error:
                                    row["error"] = str(error)
                                    tb = error.__traceback__
                                    while tb.tb_next:
                                        tb = tb.tb_next
                                    local = tb.tb_frame.f_locals
                                    row["verification"] = {
                                        key: local.get(key)
                                        for key in (
                                            "violation",
                                            "improvement",
                                            "check",
                                            "method",
                                        )
                                    }
                            row["seconds"] = time.perf_counter() - begin
                            records.append(row)
                            (BASE / "results.json").write_text(
                                json.dumps(records, indent=2)
                            )
                    print(n, scenario, seed, start, flush=True)
    sequence_search.fit_sequence_tree = sequence_tree.fit_sequence_tree
    (BASE / "environment.json").write_text(
        json.dumps(
            dict(
                python=platform.python_version(),
                numpy=np.__version__,
                scipy=scipy.__version__,
                threads=1,
                repetitions=3,
                scope="initial fits, no topology search",
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
