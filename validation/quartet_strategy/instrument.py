"""Diagnostic work counters, kept outside timed benchmark runs."""

import time
from collections import defaultdict
from contextlib import contextmanager
from functools import wraps


@contextmanager
def instrument():
    """Record nested call counts separately from benchmark timings."""
    from toytree.infer.src.search import _sequence_nni as local
    from toytree.infer.src.search import _sequence_nni_probes as probes
    from toytree.infer.src.likelihood import _sequence_parameters as parameters

    from . import candidate

    rows = defaultdict(lambda: dict(calls=0, seconds=0.0, iterations=0, evaluations=0))
    saved = []

    def patch(obj, attr, name):
        original = getattr(obj, attr)

        @wraps(original)
        def wrapper(*args, **kwargs):
            begin = time.perf_counter()
            result = None
            try:
                result = original(*args, **kwargs)
                return result
            finally:
                row = rows[name]
                row["calls"] += 1
                row["seconds"] += time.perf_counter() - begin
                row["iterations"] += int(getattr(result, "nit", 0))
                row["evaluations"] += int(getattr(result, "nfev", 0))

        saved.append((obj, attr, original))
        setattr(obj, attr, wrapper)

    patch(local.LocalNNI, "evaluate", "local_objective")
    patch(local.LocalNNI, "fit", "local_fit")
    patch(local, "adaptive_derivative", "local_derivative_check")
    patch(probes.LocalProbeCache, "objective", "local_probe")
    patch(parameters, "_joint_minimize", "joint_optimizer")
    patch(candidate, "SCIPY", "candidate_scipy")
    patch(local, "minimize", "reference_scipy")
    try:
        yield rows
    finally:
        for obj, attr, original in reversed(saved):
            setattr(obj, attr, original)
