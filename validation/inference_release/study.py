"""Release-workflow probes on held-out simulations and a public empirical alignment."""

import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np

import toytree

BASE = Path(__file__).resolve().parent


def run_case(case):
    """Record every endpoint, failure, rescored likelihood and recovery measure."""
    scenario, seed, n = case
    truth = None
    fit_model = toytree.infer.NucleotideModel()
    if scenario == "woodmouse":
        alignment = toytree.io.read_alignment(BASE / "woodmouse.fasta", format="fasta")
        fit_model = toytree.infer.NucleotideModel(
            "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
    else:
        truth = toytree.rtree.random_topology(n, seed=seed).unroot()
        for node in truth[:-1]:
            node._dist = 0.025 if not node.is_leaf() else 0.06
            if scenario == "weak" and not node.is_leaf():
                node._dist = 0.001
        truth._update()
        generating = (
            toytree.infer.NucleotideModel(
                "GTR",
                base_frequencies=[0.45, 0.1, 0.15, 0.3],
                exchangeabilities=[1, 3, 1, 1, 4, 1],
            )
            if scenario == "composition"
            else fit_model
        )
        mixture = (
            toytree.infer.SiteRateMixture.discrete_gamma(0.5, 4)
            if scenario == "gamma"
            else None
        )
        alignment = truth.pcm.simulate_sequence_alignment(
            500,
            model=generating,
            rate_mixture=mixture,
            seed=seed + 1,
            return_type="alignment",
        )
        if scenario == "missing":
            array = alignment.to_numpy()
            rng = np.random.default_rng(seed + 2)
            array[rng.random(array.shape) < 0.12] = "N"
            alignment = toytree.Alignment(array, names=alignment.names)
    before = alignment.to_numpy()
    begin = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            options = dict(
                max_evaluations=100, max_refits=30, max_cycles=3, verify_neighbors=True
            )
            if scenario == "woodmouse":
                options["fit_parameters"] = ("kappa", "base_frequencies")
            result = toytree.infer.infer_likelihood_tree(
                alignment, model=fit_model, search_kwargs=options, full=True
            )
            score = toytree.infer.sequence_tree_loglikelihood(
                result["tree"],
                alignment,
                model=result["fitted_model"],
                rate_mixture=result["rate_mixture"],
            )
            assert abs(score - result["summary"]["log_likelihood"]) < 1e-7
            assert set(result["tree"].get_tip_labels()) == set(alignment.names)
            assert all(
                np.isfinite(node.dist) and node.dist >= 0 for node in result["tree"]
            )
            assert all(c.up is node for node in result["tree"] for c in node.children)
            np.testing.assert_array_equal(before, alignment.to_numpy())
            rf = (
                None
                if truth is None
                else toytree.distance.get_treedist_rf(
                    truth, result["tree"], normalize=True
                )
            )
            row = dict(
                status="returned",
                **result["summary"],
                rescored=score,
                normalized_rf=rf,
                nsites=alignment.nsites,
                ntips=alignment.nseqs,
                errors=result["search"]["errors"],
            )
        except Exception as exc:
            row = dict(status="failed", error=f"{type(exc).__name__}: {exc}")
    row.update(
        case=case,
        seconds=time.perf_counter() - begin,
        warnings=[str(w.message) for w in caught],
    )
    return row


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(run_case(json.loads(sys.argv[1]))))
    else:
        cases = [
            (s, seed, n)
            for s in ("weak", "missing", "composition", "gamma")
            for seed in (202611, 202613)
            for n in (6, 12)
        ]
        cases += [("gamma", 202617, 30), ("woodmouse", 0, 15)]
        rows = []
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        for case in cases:
            try:
                done = subprocess.run(
                    [sys.executable, __file__, json.dumps(case)],
                    env=env,
                    capture_output=True,
                    text=True,
                    timeout=120,
                    check=True,
                )
                row = json.loads(done.stdout)
            except Exception as exc:
                row = dict(
                    case=case, status="worker_failed_or_timed_out", error=str(exc)
                )
            rows.append(row)
            (BASE / "study.json").write_text(json.dumps(rows, indent=2))
            print(
                case,
                row["status"],
                row.get("stop_reason", row.get("error")),
                flush=True,
            )
