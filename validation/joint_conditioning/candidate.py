"""Experimental diagonal scaling with unchanged joint-fit acceptance checks."""

import warnings

import numpy as np
from scipy.optimize import minimize as scipy_minimize

from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.utils import ToytreeError


def joint_fit(
    objective,
    starts,
    bounds,
    initial,
    ngroups,
    max_iter,
    tol,
    coordinate_names=None,
    probe_factory=None,
):
    """Fit deterministic starts, retaining distinct independent rejection reasons."""

    def minimize(fun, x0, *, jac, method, bounds, options):
        # Approximate branch curvature is inverse to branch length near a fit.
        if method != "L-BFGS-B":
            return scipy_minimize(
                fun, x0, jac=jac, method=method, bounds=bounds, options=options
            )
        scale = np.ones(len(x0))
        scale[:ngroups] = np.sqrt(np.maximum(x0[:ngroups], 1e-4))

        def transformed(z):
            value, gradient = fun(z * scale)
            return value, gradient * scale

        options = dict(options)
        options["gtol"] *= min(1.0, float(scale.min()))
        result = scipy_minimize(
            transformed,
            x0 / scale,
            jac=jac,
            method=method,
            bounds=[(a / s, b / s) for (a, b), s in zip(bounds, scale)],
            options=options,
        )
        result.x *= scale
        result.jac /= scale
        return result

    lower, upper = np.array(bounds).T
    check = max(1e-5, tol * 10)
    candidates, failures, attempts = [], [], []
    total_iterations = total_evaluations = calls = 0

    def evaluate(values, jac=True):
        nonlocal calls
        calls += 1
        return objective(values, jac)

    def stationarity(values, gradient):
        projected = np.asarray(gradient).copy()
        projected[(values <= lower + 1e-8) & (projected > 0)] = 0
        projected[(values >= upper - 1e-8) & (projected < 0)] = 0
        return float(np.max(np.abs(projected)))

    for start_index, start in enumerate(starts):
        stages = []
        attempt = dict(
            start=start_index,
            stages=stages,
            accepted=False,
            verification=None,
            reasons=[],
        )
        attempts.append(attempt)
        stage_start = start
        for method in ("L-BFGS-B", "SLSQP"):
            before = calls
            options = (
                {
                    "maxiter": int(max_iter),
                    "gtol": tol * 0.1,
                    "ftol": 1e-14,
                    "maxls": 50,
                }
                if method == "L-BFGS-B"
                else {"maxiter": int(max_iter), "ftol": 1e-14}
            )
            fit = minimize(
                evaluate,
                stage_start,
                jac=True,
                method=method,
                bounds=bounds,
                options=options,
            )
            total_iterations += int(fit.nit)
            total_evaluations += int(fit.nfev)
            value, gradient = evaluate(fit.x)
            finite = bool(
                np.isfinite(value)
                and np.isfinite(fit.fun)
                and np.isfinite(fit.x).all()
                and np.isfinite(gradient).all()
            )
            violation = stationarity(fit.x, gradient) if finite else np.inf
            stages.append(
                dict(
                    method=method,
                    success=bool(fit.success),
                    message=str(fit.message),
                    iterations=int(fit.nit),
                    evaluations=int(fit.nfev),
                    objective_evaluations=calls - before,
                    value=float(value),
                    projected_gradient=violation,
                    optimality_tolerance=check,
                )
            )
            if fit.success and finite and violation <= check:
                break
            if not np.isfinite(fit.x).all():
                break
            stage_start = fit.x
        label = "L-BFGS-B" if len(stages) == 1 else "SLSQP (after L-BFGS-B)"
        reasons = attempt["reasons"]
        if not fit.success:
            reasons.append("optimizer_nonconvergence")
        if not finite:
            reasons.append("nonfinite_result")
        if reasons:
            failures.append(", ".join(reasons) + ": " + str(fit.message))
            continue
        before = calls
        branch_probe = probe_factory(fit.x) if probe_factory is not None else None

        def probe(values, index):
            """Count cached branch probes just like full objective probes."""
            nonlocal calls
            if branch_probe is not None and index < ngroups:
                calls += 1
                return branch_probe(index, values[index])
            return evaluate(values, False)

        coordinate_records = []
        for i, x in enumerate(fit.x):
            baseline_error = None
            if branch_probe is not None and i < ngroups:
                baseline_error = abs(probe(fit.x, i) - value)
                if not np.isfinite(baseline_error) or baseline_error > 1e-10:
                    reasons.append("cached_likelihood_disagreement")
            numeric = adaptive_derivative(
                lambda values, jac=False: probe(values, i),
                fit.x,
                i,
                bounds,
                check,
                value,
            )
            name = (
                coordinate_names[i]
                if coordinate_names is not None
                else (f"split_{i}" if i < ngroups else f"parameter_{i-ngroups}")
            )
            discrepancy = abs(numeric["estimate"] - gradient[i])
            coordinate_records.append(
                dict(
                    coordinate=i,
                    name=name,
                    kind="branch_length" if i < ngroups else "model_parameter",
                    value=float(x),
                    lower=float(lower[i]),
                    upper=float(upper[i]),
                    analytic=float(gradient[i]),
                    discrepancy=float(discrepancy),
                    tolerance=check,
                    cached_baseline_error=baseline_error,
                    **numeric,
                )
            )
            if not numeric["converged"]:
                reasons.append("numerical_derivative_unresolved")
            elif discrepancy > check:
                reasons.append("derivative_disagreement")
        flat, improvement = [], 0.0
        improvement_coordinate = None
        for i, x in enumerate(fit.x):
            h = max(1e-6, abs(x) * 1e-4)
            small, wide = [], []
            for scale, destination in [(h, small), (max(0.01, abs(x) * 0.1), wide)]:
                for sign in (-1, 1):
                    trial = fit.x.copy()
                    trial[i] = np.clip(x + sign * scale, lower[i], upper[i])
                    destination.append(probe(trial, i))
            gain = value - min(small)
            if gain > improvement:
                improvement, improvement_coordinate = gain, i
            flat.append(all(abs(v - value) < 1e-12 for v in wide))
        if violation > check:
            reasons.append("projected_gradient_violation")
        if improvement > 1e-9:
            reasons.append("improving_feasible_perturbation")
        if value > initial + 1e-9:
            reasons.append("worse_than_input")
        if all(flat[:ngroups]):
            reasons.append("all_branch_lengths_flat")
        reasons[:] = list(dict.fromkeys(reasons))
        verification = dict(
            passed=not reasons,
            reasons=reasons.copy(),
            coordinates=coordinate_records,
            projected_gradient=violation,
            optimality_tolerance=check,
            feasible_improvement=float(improvement),
            improvement_coordinate=improvement_coordinate,
            improvement_tolerance=1e-9,
            value=float(value),
            initial_value=float(initial),
            nonworsening_tolerance=1e-9,
            all_branch_lengths_flat=bool(all(flat[:ngroups])),
            flatness_tolerance=1e-12,
            objective_evaluations=calls - before,
            branch_probe_backend="cached" if branch_probe is not None else "full",
            cached_baseline_tolerance=1e-10,
        )
        # Drop partial-likelihood arrays before fitting the next starting point.
        branch_probe = None
        attempt["verification"] = verification
        if reasons:
            failures.append(
                "independent derivative, optimality or flatness check failed: "
                + ", ".join(reasons)
            )
            continue
        attempt["accepted"] = True
        candidates.append((value, fit, label, np.array(flat), violation, verification))
    if not candidates:
        error = ToytreeError(
            "Joint sequence fitting did not converge or failed verification: "
            + "; ".join(failures)
        )
        error.diagnostics = dict(
            attempts=attempts, objective_evaluations=calls, optimality_tolerance=check
        )
        raise error
    _, fit, method, flat, violation, verification = min(
        candidates, key=lambda item: item[0]
    )
    fit.verification, fit.attempts = verification, attempts
    if failures:
        warnings.warn(
            "Some parameter-fitting starts failed verification; "
            "returning the best verified fit.",
            UserWarning,
            stacklevel=3,
        )
    return fit, method, flat, violation, total_iterations, total_evaluations, failures
