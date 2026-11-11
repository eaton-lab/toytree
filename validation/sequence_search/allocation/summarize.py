"""Verify allocation-study budgets and produce matched-case comparisons."""

import json
from pathlib import Path

import numpy as np

BASE = Path(__file__).parent
rows = [json.loads(p.read_text()) for p in sorted(BASE.glob("worker-*.json"))]
comparisons = []
for n in (30, 60, 100):
    for seed in (17, 29):
        cases = {
            r["strategy"]: r
            for r in rows
            if r.get("taxa") == n and r.get("seed") == seed
        }
        if set(cases) != {"uncapped", "short", "long", "random"}:
            continue
        baseline = cases["uncapped"]
        valid = {k: r for k, r in cases.items() if "score" in r and "error" not in r}
        for r in valid.values():
            assert r["proposals"] <= r["proposal_budget"]
            assert r["full_refits"] <= r["refit_budget"]
            assert r["proposals"] == sum(a["proposals"] for a in r["attempts"])
            assert r["full_refits"] == sum(a["full_refits"] for a in r["attempts"])
            if "initial_score" in baseline:
                assert abs(r["initial_score"] - baseline["initial_score"]) < 1e-6
            if r["strategy"] in ("short", "long"):
                for a in r["attempts"]:
                    assert (
                        a["proposals"]
                        <= a["proposal_limit"]
                        <= r["proposals_per_attempt"]
                    )
                    assert (
                        a["full_refits"] <= a["refit_limit"] <= r["refits_per_attempt"]
                    )
                assert np.all(
                    np.diff([a["best_log_likelihood"] for a in r["attempts"]]) >= 0
                )
        comparisons.append(
            dict(
                taxa=n,
                seed=seed,
                winner=max(valid, key=lambda k: valid[k]["score"]) if valid else None,
                gains_vs_uncapped={
                    k: r["score"] - baseline["score"] for k, r in valid.items()
                }
                if "score" in baseline
                else {},
                seconds={k: r["seconds"] for k, r in valid.items()},
                gains_per_second={k: r["gain_per_second"] for k, r in valid.items()},
                rf={k: r["rf"] for k, r in valid.items()},
                attempts={k: r["attempts_run"] for k, r in valid.items()},
                complete={k: r["complete"] for k, r in valid.items()},
                errors={k: r["error"] for k, r in cases.items() if "error" in r},
            )
        )
profiles = []
for path in sorted(BASE.glob("profile-*.json")):
    r = json.loads(path.read_text())
    funcs = r.get("functions", [])

    def cumulative(name, file=None):
        """Read inclusive timings without adding overlapping call stacks."""
        return sum(
            f["cumulative_seconds"]
            for f in funcs
            if f["name"] == name and (file is None or f["file"] == file)
        )

    total = cumulative("fit_sequence_tree")
    optimizer = cumulative("minimize", "_minimize.py")
    prep = cumulative("__init__", "sequence_tree.py")
    profiles.append(
        dict(
            file=path.name,
            seconds=r.get("seconds"),
            error=r.get("error"),
            fit_seconds=total,
            optimizer_seconds=optimizer,
            preparation_seconds=prep,
            outside_optimizer_seconds=total - optimizer,
            pruning_seconds=cumulative("evaluate", "sequence_tree.py"),
            numerical_score_seconds=cumulative("numerical_score"),
            solver=r.get("solver"),
        )
    )
summary = dict(
    cases=comparisons,
    profiles=profiles,
    recorded_workers=len(rows),
    recorded_profiles=len(profiles),
    failed_workers=sum("error" in r for r in rows),
    incomplete_workers=sum(not r.get("complete", False) for r in rows),
    failed_attempts=sum(
        bool(a.get("error") or a.get("errors"))
        for r in rows
        for a in r.get("attempts", [])
    ),
)
(BASE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
