"""Replay the two saved partial-scan cases without changing frozen baselines."""

import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "search_strategy_comparison"))
import diagnose  # noqa: E402

rows = []
for n in (30, 100):
    config = dict(n=n, scenario="short_internal", seed=73, start="random")
    row = diagnose.inspect(config)
    original = json.loads(
        (
            BASE.parent
            / "search_strategy_comparison"
            / f"work-{n}-short_internal-73-random-adaptive-0.json"
        ).read_text()
    )
    row["previous_score"] = original["score"]
    assert row["score"] > row["previous_score"]
    assert row["proposals"] == diagnose.study.LIMITS[n][0]
    assert row["full_refits"] <= diagnose.study.LIMITS[n][1]
    assert abs(row["score"] - row["max_verified_refitted_score"]) < 1e-8
    rows.append(row)
    (BASE / "results.json").write_text(json.dumps(rows, indent=2))
    print(n, row["previous_score"], row["score"], row["full_refits"], flush=True)
