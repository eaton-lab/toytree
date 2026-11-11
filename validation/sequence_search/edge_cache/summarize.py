"""Check paired numerical outputs and summarize three-repetition timings."""

import json
from pathlib import Path

import numpy as np

BASE = Path(__file__).parent
rows = []
for n in (30, 100):
    for kind in ("homogeneous", "gamma", "search"):
        pairs = []
        for rep in range(3):
            pair = [
                json.loads((BASE / f"{n}-{kind}-{rep}-{impl}.json").read_text())
                for impl in ("full", "cached")
            ]
            a, b = pair
            assert "error" not in a and "error" not in b, pair
            assert a["topology"] == b["topology"]
            assert a["stop_reason"] == b["stop_reason"]
            assert a["proposals"] == b["proposals"]
            assert a["full_refits"] == b["full_refits"]
            np.testing.assert_allclose(
                a["likelihood"], b["likelihood"], atol=1e-8, rtol=0
            )
            np.testing.assert_allclose(
                a["lengths"], b["lengths"], atol=1e-10, rtol=1e-10
            )
            assert a["solver"]["success"] and b["solver"]["success"]
            pairs.append(pair)
        seconds = [float(np.median([p[i]["seconds"] for p in pairs])) for i in (0, 1)]
        memory = [float(np.median([p[i]["peak_mib"] for p in pairs])) for i in (0, 1)]
        rows.append(
            dict(
                taxa=n,
                kind=kind,
                full_seconds=seconds[0],
                cached_seconds=seconds[1],
                runtime_reduction_percent=100 * (1 - seconds[1] / seconds[0]),
                full_peak_mib=memory[0],
                cached_peak_mib=memory[1],
                max_score_difference=max(
                    abs(a["likelihood"] - b["likelihood"]) for a, b in pairs
                ),
            )
        )
(BASE / "summary.json").write_text(json.dumps(rows, indent=2))
print(json.dumps(rows, indent=2))
