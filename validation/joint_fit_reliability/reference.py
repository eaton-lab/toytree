"""Frozen pre-hardening joint optimizer, for differential validation only."""
import warnings
import numpy as np
from scipy.optimize import minimize
from toytree.utils import ToytreeError

def numerical_score(objective, values, index, bounds, step=1e-5):
    """Take a feasible centered or one-sided numerical derivative."""
    h = max(step, abs(values[index]) * step)
    a, b = values.copy(), values.copy()
    a[index] = max(bounds[index][0], values[index] - h)
    b[index] = min(bounds[index][1], values[index] + h)
    return (objective(b, False) - objective(a, False)) / (b[index] - a[index])


def joint_fit(objective, starts, bounds, initial, ngroups, max_iter, tol):
    """Fit each deterministic start and independently verify candidate optima."""
    lower, upper = np.array(bounds).T
    check = max(1e-5, tol * 10)
    candidates, failures = [], []
    total_iterations = total_evaluations = 0
    for start in starts:
        method = "L-BFGS-B"
        fit = minimize(
            objective,
            start,
            jac=True,
            method=method,
            bounds=bounds,
            options={
                "maxiter": int(max_iter),
                "gtol": tol * 0.1,
                "ftol": 1e-14,
                "maxls": 50,
            },
        )
        total_iterations += int(fit.nit)
        total_evaluations += int(fit.nfev)
        projected = np.asarray(fit.jac).copy()
        projected[(fit.x <= lower + 1e-8) & (projected > 0)] = 0
        projected[(fit.x >= upper - 1e-8) & (projected < 0)] = 0
        if not fit.success or np.max(np.abs(projected)) > check:
            fit = minimize(
                objective,
                fit.x,
                jac=True,
                method="SLSQP",
                bounds=bounds,
                options={"maxiter": int(max_iter), "ftol": 1e-14},
            )
            method = "SLSQP (after L-BFGS-B)"
            total_iterations += int(fit.nit)
            total_evaluations += int(fit.nfev)
        if not fit.success or not np.isfinite(fit.fun):
            failures.append(str(fit.message))
            continue
        value, gradient = objective(fit.x)
        independent = np.array(
            [
                numerical_score(objective, fit.x, i, bounds, 5e-5)
                for i in range(len(fit.x))
            ]
        )
        interior = (fit.x > lower + 1e-5) & (fit.x < upper - 1e-5)
        projected = gradient.copy()
        projected[(fit.x <= lower + 1e-8) & (projected > 0)] = 0
        projected[(fit.x >= upper - 1e-8) & (projected < 0)] = 0
        violation = float(np.max(np.abs(projected)))
        flat, improvement = [], 0.0
        for i, x in enumerate(fit.x):
            # Separate feasible local probes, including substantially wider
            # probes for flatness; neither uses the optimizer's model step.
            h = max(1e-6, abs(x) * 1e-4)
            small, wide = [], []
            for scale, destination in [(h, small), (max(0.01, abs(x) * 0.1), wide)]:
                for sign in (-1, 1):
                    trial = fit.x.copy()
                    trial[i] = np.clip(x + sign * scale, lower[i], upper[i])
                    destination.append(objective(trial, False))
            improvement = max(improvement, value - min(small))
            flat.append(all(abs(v - value) < 1e-12 for v in wide))
        if (
            not np.isfinite(gradient).all()
            or not np.isfinite(independent).all()
            or np.max(np.abs(independent[interior] - gradient[interior]), initial=0)
            > check
            or violation > check
            or improvement > 1e-9
            or value > initial + 1e-9
            or all(flat[:ngroups])
        ):
            failures.append(
                "independent derivative, optimality or flatness check failed"
            )
            continue
        candidates.append((value, fit, method, np.array(flat), violation))
    if not candidates:
        raise ToytreeError(
            "Joint sequence fitting did not converge or failed verification: "
            + "; ".join(failures)
        )
    _, fit, method, flat, violation = min(candidates, key=lambda item: item[0])
    if failures:
        warnings.warn(
            "Some parameter-fitting starts failed verification; "
            "returning the best verified fit.",
            UserWarning,
            stacklevel=3,
        )
    return fit, method, flat, violation, total_iterations, total_evaluations, failures
