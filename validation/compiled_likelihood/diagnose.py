"""Capture failed verification coordinates without changing their acceptance."""

import inspect
import json
from pathlib import Path

import numpy as np

from toytree.infer.src.likelihood import sequence_tree as module
from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from validation.empirical_search.study import run

from .adapters import backend

records = []
original = module.ToytreeError


class CapturedError(original):
    """Record diagnostic coordinates without changing failure acceptance."""

    def __init__(self, message):
        super().__init__(message)
        scope = inspect.currentframe().f_back.f_locals
        if "independent" not in message or "finite_gradient" not in scope:
            return
        actual = scope["gradient"]
        numerical = np.asarray(scope["finite_gradient"])
        indices = np.flatnonzero(
            scope["interior"] & (np.abs(actual - numerical) > scope["check"])
        )
        rows = []
        # The reference probes were deleted before raising; rebuild independently.
        probes = module.FixedEdgeLikelihood(
            scope["context"],
            scope["expand"](scope["values"]),
            scope["groups"],
            scope["shares"],
        )
        for i in indices:
            result = adaptive_derivative(
                lambda x, gradient=False: probes.objective(i, x[0]),
                np.array([scope["values"][i]]),
                0,
                [(0.0, scope["max_length"])],
                scope["check"],
                scope["value"],
            )
            rows.append(
                dict(
                    coordinate=int(i),
                    length=float(scope["values"][i]),
                    analytic=float(actual[i]),
                    fixed_step=float(numerical[i]),
                    adaptive=result,
                )
            )
        with backend("reference"):
            reference_value, reference_gradient = scope["objective"](scope["values"])
        records.append(
            dict(
                message=message,
                check=scope["check"],
                coordinates=rows,
                value_difference=float(scope["value"] - reference_value),
                max_gradient_difference=float(
                    np.max(np.abs(actual - reference_gradient))
                ),
                projected_violation=scope.get("violation"),
                probe_improvement=scope.get("improvement"),
            )
        )


try:
    module.ToytreeError = CapturedError
    outcomes = []
    for _ in range(3):
        with backend("combined"):
            row = run(("woodmouse", "distance", "small"))
        outcomes.append(
            {k: row[k] for k in ("score", "stop", "errors", "proposals", "full_refits")}
        )
        if records:
            break
finally:
    module.ToytreeError = original
Path("validation/compiled_likelihood/results/verification-diagnosis.json").write_text(
    json.dumps(dict(outcomes=outcomes, failures=records), indent=2)
)
