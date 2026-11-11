"""Fixed-model pair-distance simulation validation using independent exponentials."""

import json
import time
import warnings
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm

from toytree.infer import sequence_distance_matrix_ml

HERE = Path(__file__).resolve().parent


def run():
    """Record recovery and failures across alignment lengths and divergence."""
    rng = np.random.default_rng(421)
    rows = []
    start = time.perf_counter()
    for model, pi, rates, options in [
        ("JC69", [0.25] * 4, [1] * 6, {}),
        ("HKY85", [0.4, 0.1, 0.2, 0.3], [1, 3, 1, 1, 3, 1], {"kappa": 3}),
        (
            "GTR",
            [0.4, 0.1, 0.2, 0.3],
            [1, 2, 3, 4, 5, 6],
            {"exchangeabilities": [1, 2, 3, 4, 5, 6]},
        ),
    ]:
        pi = np.array(pi)
        # Construct Q independently of the new model implementation.
        q = np.zeros((4, 4))
        q[np.triu_indices(4, 1)] = rates
        q += q.T
        q *= pi[None, :]
        np.fill_diagonal(q, -q.sum(axis=1))
        q /= -pi @ np.diag(q)
        if model != "JC69":
            options["base_frequencies"] = pi
        for length in [100, 1000, 10000]:
            for distance in [0.05, 0.5, 2.0]:
                joint = (pi[:, None] * expm(q * distance)).ravel()
                estimates, failures = [], []
                for _ in range(20):
                    patterns = rng.choice(16, size=length, p=joint)
                    alignment = {
                        "a": "".join(np.array(list("ACGT"))[patterns // 4]),
                        "b": "".join(np.array(list("ACGT"))[patterns % 4]),
                    }
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        result = sequence_distance_matrix_ml(
                            alignment,
                            model=model,
                            on_invalid="nan",
                            full=True,
                            **options,
                        )
                    value = result["distances"].iloc[0, 1]
                    if np.isfinite(value):
                        estimates.append(value)
                    else:
                        failures.extend(result["invalid_pairs"].reason.tolist())
                errors = np.array(estimates) - distance
                rows.append(
                    dict(
                        model=model,
                        length=length,
                        distance=distance,
                        n_requested=20,
                        n_successful=len(estimates),
                        failures=failures,
                        bias=float(errors.mean()) if len(errors) else None,
                        rmse=float(np.sqrt(np.mean(errors**2)))
                        if len(errors)
                        else None,
                    )
                )
    result = dict(
        seed=421,
        numpy_version=np.__version__,
        scipy_version=scipy.__version__,
        runtime_seconds=time.perf_counter() - start,
        cases=rows,
    )
    (HERE / "simulation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(
        f"540 fits: {result['runtime_seconds']:.2f}s; "
        f"{sum(len(row['failures']) for row in rows)} explicit failures"
    )


if __name__ == "__main__":
    run()
