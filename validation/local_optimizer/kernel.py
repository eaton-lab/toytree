"""Experimental compiled bounded five-edge BFGS; never imported by production."""

import numpy as np
from numba import njit

from toytree.infer.src.search._sequence_nni_numba import local
from toytree.infer.src.likelihood._sequence_transition_numba import checked_transitions


@njit(cache=True, fastmath=False, error_model="numpy")
def objective(x, data):
    """Evaluate local likelihood and gradient without Python callbacks."""
    (
        sides,
        logs,
        order,
        rates,
        weights,
        counts,
        unknown,
        pi,
        q,
        eigen,
        vectors,
        nsites,
    ) = data
    matrices, status = checked_transitions(x, rates, eigen, vectors, pi)
    if status:
        return np.inf, np.zeros(5)
    derivatives = np.empty_like(matrices)
    for edge in range(5):
        for cat in range(len(rates)):
            derivatives[edge, cat] = rates[cat] * (q @ matrices[edge, cat])
    values, scores = local(sides, matrices, derivatives, pi, order, logs, True)
    total = 0.0
    gradient = np.zeros(5)
    log_weights = np.log(weights)
    if len(rates) == 1:
        for site in range(len(counts)):
            if unknown[site]:
                continue
            total += counts[site] * values[0, site]
            for edge in range(5):
                gradient[edge] += counts[site] * scores[0, site, edge]
        return -total / nsites, -gradient / nsites
    for site in range(len(counts)):
        if unknown[site]:
            continue
        maximum = -np.inf
        for cat in range(len(rates)):
            maximum = max(maximum, values[cat, site] + log_weights[cat])
        if not np.isfinite(maximum):
            return np.inf, np.zeros(5)
        normalizer = 0.0
        for cat in range(len(rates)):
            normalizer += np.exp(values[cat, site] + log_weights[cat] - maximum)
        value = maximum + np.log(normalizer)
        total += counts[site] * value
        for cat in range(len(rates)):
            responsibility = np.exp(values[cat, site] + log_weights[cat] - value)
            for edge in range(5):
                gradient[edge] += (
                    counts[site] * responsibility * scores[cat, site, edge]
                )
    return -total / nsites, -gradient / nsites


@njit(cache=True, fastmath=False)
def optimize(start, upper, maxiter, tolerance, data):
    """Projected BFGS with an Armijo search; report failure for public fallback."""
    x = start.copy()
    value, gradient = objective(x, data)
    evaluations = 1
    previous_value = np.inf
    hessian = np.eye(5)
    for iteration in range(maxiter):
        projected = gradient.copy()
        for i in range(5):
            if (x[i] <= 1e-8 and gradient[i] > 0) or (
                x[i] >= upper - 1e-8 and gradient[i] < 0
            ):
                projected[i] = 0
        norm = np.max(np.abs(projected))
        # Match the reference function tolerance, while retaining its
        # separately enforced projected-gradient acceptance threshold.
        flat = np.isfinite(previous_value) and abs(
            previous_value - value
        ) <= 1e-14 * max(1.0, abs(previous_value), abs(value))
        if norm <= tolerance or (flat and norm <= max(1e-5, 100 * tolerance)):
            return x, value, gradient, True, evaluations, iteration
        direction = -hessian @ projected
        for i in range(5):
            if (x[i] <= 0 and direction[i] < 0) or (x[i] >= upper and direction[i] > 0):
                direction[i] = 0
        if np.dot(direction, gradient) >= 0:
            direction = -projected
            hessian = np.eye(5)
        step = 1.0
        accepted = False
        for attempt in range(40):
            trial = np.minimum(upper, np.maximum(0, x + step * direction))
            delta = trial - x
            trial_value, trial_gradient = objective(trial, data)
            evaluations += 1
            if np.isfinite(trial_value) and trial_value <= value + 1e-4 * np.dot(
                gradient, delta
            ):
                accepted = True
                break
            step *= 0.5
        if not accepted:
            return x, value, gradient, False, evaluations, iteration
        y = trial_gradient - gradient
        curvature = np.dot(y, delta)
        if curvature > 1e-14:
            hy = hessian @ y
            coefficient = (curvature + np.dot(y, hy)) / (curvature * curvature)
            for i in range(5):
                for j in range(5):
                    hessian[i, j] += (
                        coefficient * delta[i] * delta[j]
                        - (hy[i] * delta[j] + delta[i] * hy[j]) / curvature
                    )
        previous_value = value
        x, value, gradient = trial, trial_value, trial_gradient
    return x, value, gradient, False, evaluations, maxiter
