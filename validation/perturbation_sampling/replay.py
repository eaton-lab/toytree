"""Paired end-to-end fixed-allocation replays; keep frozen outcomes untouched."""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "search_strategy_comparison"))
import study  # noqa: E402

import toytree  # noqa: E402
from toytree.infer.src.search import sequence_perturb  # noqa: E402


def worker(method):
    """Replay one bounded search and verify frozen walks and results."""
    original = json.loads(
        (
            BASE.parent
            / "search_strategy_comparison"
            / "work-100-short_internal-73-bionj-fixed-0.json"
        ).read_text()
    )
    config = original["config"]
    _, alignment, mixture, starts = study.prior.data(100, "short_internal", 73)
    production = sequence_perturb._sample_nni_neighbor
    calls = []

    def measured(tree, rng):
        begin = time.perf_counter()
        if method == "old":
            neighbors = list(toytree.mod.iter_nni_n(tree, n=1, order="sorted"))
            result = neighbors[int(rng.integers(len(neighbors)))]
        else:
            result = production(tree, rng)
        calls.append(time.perf_counter() - begin)
        return result

    sequence_perturb._sample_nni_neighbor = measured
    result = study.search_run(starts["bionj"], alignment, mixture, config)
    result["method"] = method
    result["sampling_seconds"] = sum(calls)
    result["sampling_calls"] = len(calls)
    result["matches_frozen"] = (
        all(result[k] == original[k] for k in ("topology", "proposals", "full_refits"))
        and abs(result["score"] - original["score"]) < 1e-7
    )
    assert result["matches_frozen"]
    assert [tuple(r["walk"]) for r in result["chunks"]] == [
        tuple(r["walk"]) for r in original["chunks"]
    ]
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(sys.argv[1])))
    else:
        rows = []
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        for rep in range(3):
            for method in ("old", "new") if rep % 2 == 0 else ("new", "old"):
                try:
                    done = subprocess.run(
                        [sys.executable, __file__, method],
                        env=env,
                        capture_output=True,
                        text=True,
                        timeout=150,
                        check=True,
                    )
                    row = json.loads(done.stdout)
                except Exception as error:
                    row = dict(method=method, error=str(error))
                row["repetition"] = rep
                rows.append(row)
                (BASE / "replay.json").write_text(json.dumps(rows, indent=2))
                print(
                    rep, method, row.get("search_seconds", row.get("error")), flush=True
                )
