"""Reversible nucleotide parameter coordinates and verified joint optimization."""

import warnings
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import softmax

from toytree.infer.src._shared._sequence_search_config import setting
from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.utils import ToytreeError


class ModelCoordinates:
    """Map identifiable model parameters to finite optimizer coordinates.

    Rate coordinates precede three frequency coordinates regardless of selection
    order. TN93 has two transition ratios; GTR has five ratios relative to GT=1.
    """

    def __init__(
        self,
        model,
        selected,
        kappa_bounds,
        min_frequency,
        exchangeability_bounds=(1e-3, 1e3),
    ):
        if isinstance(selected, str):
            raise ToytreeError("fit_parameters must be a sequence of parameter names.")
        try:
            selected = tuple(selected)
        except TypeError as exc:
            raise ToytreeError("fit_parameters must be a sequence.") from exc
        if any(not isinstance(s, str) for s in selected) or len(set(selected)) != len(
            selected
        ):
            raise ToytreeError("fit_parameters requires unique parameter names.")
        allowed = {
            "JC69": set(),
            "K80": {"kappa"},
            "F81": {"base_frequencies"},
            "HKY85": {"kappa", "base_frequencies"},
            "TN93": {"kappa", "base_frequencies"},
            "GTR": {"exchangeabilities", "base_frequencies"},
        }[model.name]
        if set(selected) - allowed:
            raise ToytreeError(
                f"Unsupported fit_parameters for {model.name}; "
                f"allowed selections are {sorted(allowed)}."
            )
        self.model, self.selected = model, selected
        self.bounds, self.starts, self.neutral = [], [], []
        self.rate_groups, self.rate_names = [], []
        self.rate_bounds = (np.nan, np.nan)
        # Fixed rates can retain their original scale. Only estimated GTR rates
        # require conversion to the GT reference; branch-only behavior is unchanged.
        self.rates = model._rates.copy()
        if model.name in ("K80", "HKY85", "TN93"):
            self.rates /= self.rates[0]
        if "kappa" in selected:
            self.rate_groups = [(1, 4)] if model.name != "TN93" else [(1,), (4,)]
            self.rate_names = (
                ["kappa"] if model.name != "TN93" else ["kappa_AG", "kappa_CT"]
            )
            option, limits, neutral = "kappa_bounds", kappa_bounds, 2.0
        elif "exchangeabilities" in selected:
            with np.errstate(over="ignore", invalid="ignore"):
                self.rates /= self.rates[-1]
            self.rate_groups = [(i,) for i in range(5)]
            self.rate_names = [f"r_{pair}" for pair in ("AC", "AG", "AT", "CG", "CT")]
            option, limits, neutral = (
                "exchangeability_bounds",
                exchangeability_bounds,
                1.0,
            )
        self.nrates = len(self.rate_groups)
        if self.nrates:
            try:
                if len(limits) != 2 or any(
                    isinstance(v, (bool, np.bool_)) for v in limits
                ):
                    raise ValueError
                lo, hi = map(float, limits)
                initial = [self.rates[indices[0]] for indices in self.rate_groups]
                if not 0 < lo < hi < np.inf or not np.log(lo) < np.log(hi):
                    raise ValueError
                if not all(lo <= value <= hi for value in initial):
                    raise ValueError
            except (TypeError, ValueError, OverflowError) as exc:
                raise ToytreeError(
                    f"Invalid {option} or starting rate ratios outside bounds."
                ) from exc
            self.rate_bounds = (lo, hi)
            self.bounds.extend([(np.log(lo), np.log(hi))] * self.nrates)
            self.starts.extend(np.log(initial))
            self.neutral.extend(
                np.log(neutral) if lo <= neutral <= hi else x for x in self.starts
            )
        self.floor = 0.0
        if "base_frequencies" in selected:
            if (
                isinstance(min_frequency, (bool, np.bool_))
                or not np.isscalar(min_frequency)
                or not np.isreal(min_frequency)
            ):
                raise ToytreeError(
                    "min_frequency must be a positive number below 0.25."
                )
            try:
                self.floor = float(min_frequency)
            except (TypeError, ValueError) as exc:
                raise ToytreeError(
                    "min_frequency must be a positive number below 0.25."
                ) from exc
            if not 0 < self.floor < 0.25 or (model._pi <= self.floor).any():
                raise ToytreeError(
                    "Starting frequencies must exceed min_frequency, "
                    "which must be between 0 and 0.25."
                )
            mass = (model._pi - self.floor) / (1 - 4 * self.floor)
            self.starts.extend(np.log(mass[:3] / mass[3]))
            self.neutral.extend([0.0, 0.0, 0.0])
            self.bounds.extend([(-np.inf, np.inf)] * 3)
        self.starts, self.neutral = np.array(self.starts), np.array(self.neutral)

    def _rates_at(self, values):
        rates = self.rates.copy()
        for coordinate, indices in enumerate(self.rate_groups):
            rates[list(indices)] = np.exp(values[coordinate])
        return rates

    @lru_cache(maxsize=16)
    def _decode(self, values):
        rates = self._rates_at(values)
        frequencies = self.model._pi
        if "base_frequencies" in self.selected:
            frequencies = self.floor + (1 - 4 * self.floor) * softmax(
                [*values[self.nrates :], 0.0]
            )
        kwargs = {}
        if self.model.name in ("K80", "HKY85"):
            kwargs["kappa"] = rates[1]
        elif self.model.name == "TN93":
            kwargs["kappa"] = rates[[1, 4]]
        elif self.model.name == "GTR":
            kwargs["exchangeabilities"] = rates
        if self.model.name not in ("JC69", "K80"):
            kwargs["base_frequencies"] = frequencies
        return NucleotideModel(self.model.name, **kwargs)

    def decode(self, values):
        """Reuse only exact model coordinates in a bounded cache."""
        if not self.selected:
            return self.model
        return self._decode(tuple(float(v) for v in values))

    def derivatives(self, values):
        """Differentiate normalized Q and root frequencies analytically.

        A common exchangeability scale cancels in Q / mean_rate. For fixed
        extreme rates, rescale before arithmetic without differentiating a scale
        that does not depend on any selected rate coordinate.
        """
        model = self.decode(values)
        pi = model._pi
        size = len(values)
        dpi = np.zeros((size, 4))
        relative = self._rates_at(values)
        if not self.nrates:
            relative /= relative.max()
        rates = np.zeros((4, 4))
        upper = np.triu_indices(4, 1)
        rates[upper] = relative
        rates += rates.T
        drates = np.zeros((size, 4, 4))
        for coordinate, indices in enumerate(self.rate_groups):
            for index in indices:
                a, b = upper[0][index], upper[1][index]
                drates[coordinate, a, b] = drates[coordinate, b, a] = relative[index]
        if "base_frequencies" in self.selected:
            mass = softmax([*values[self.nrates :], 0.0])
            dpi[self.nrates :] = (1 - 4 * self.floor) * (
                np.diag(mass) - np.outer(mass, mass)
            )[:3]
        raw = rates * pi[None, :]
        diagonal = np.arange(4)
        raw[diagonal, diagonal] = -raw.sum(axis=1)
        draw = drates * pi[None, None, :] + rates[None] * dpi[:, None, :]
        draw[:, diagonal, diagonal] = -draw.sum(axis=2)
        mean = -pi @ np.diag(raw)
        dmean = -(dpi @ np.diag(raw) + np.einsum("i,kii->k", pi, draw))
        dq = (draw - model._q[None] * dmean[:, None, None]) / mean
        return dq, dpi

    def table(self, fitted, flat):
        """Report transition ratios, GT-referenced fitted GTR rates and frequencies."""
        rows = []
        if self.model.name in ("K80", "HKY85", "TN93"):
            labels = (
                [("kappa", 1)]
                if self.model.name != "TN93"
                else [("kappa_AG", 1), ("kappa_CT", 4)]
            )
            initial = self.model._rates / self.model._rates[0]
            final = fitted._rates / fitted._rates[0]
        elif self.model.name == "GTR" and "exchangeabilities" in self.selected:
            labels = [
                (f"r_{pair}", i)
                for i, pair in enumerate(("AC", "AG", "AT", "CG", "CT", "GT"))
            ]
            initial, final = self.rates, fitted._rates / fitted._rates[-1]
        else:
            labels = []
        for label, index in labels:
            estimated = label in self.rate_names
            lo, hi = self.rate_bounds if estimated else (np.nan, np.nan)
            value = final[index]
            rows.append(
                dict(
                    parameter=label,
                    initial=initial[index],
                    fitted=value,
                    estimated=estimated,
                    lower=lo,
                    upper=hi,
                    at_bound=estimated
                    and (value <= lo * (1 + 1e-5) or value >= hi * (1 - 1e-5)),
                    locally_flat=bool(flat[self.rate_names.index(label)])
                    if estimated
                    else False,
                )
            )
        for idx, base in enumerate("ACGT"):
            estimated = "base_frequencies" in self.selected
            value = fitted._pi[idx]
            rows.append(
                dict(
                    parameter=f"pi_{base}",
                    initial=self.model._pi[idx],
                    fitted=value,
                    estimated=estimated,
                    lower=self.floor if estimated else np.nan,
                    upper=1 - 3 * self.floor if estimated else np.nan,
                    at_bound=estimated
                    and (
                        value <= self.floor + 1e-7 or value >= 1 - 3 * self.floor - 1e-7
                    ),
                    locally_flat=bool(any(flat[self.nrates :])) if estimated else False,
                )
            )
        return pd.DataFrame(rows).set_index("parameter")


def numerical_score(objective, values, index, bounds, step=1e-5):
    """Take a feasible centered or one-sided numerical derivative."""
    h = max(step, abs(values[index]) * step)
    a, b = values.copy(), values.copy()
    a[index] = max(bounds[index][0], values[index] - h)
    b[index] = min(bounds[index][1], values[index] + h)
    return (objective(b, False) - objective(a, False)) / (b[index] - a[index])


def _joint_minimize(fun, x0, *, ngroups, jac, method, bounds, options):
    """Balance branch/model curvature while verifying in original coordinates.

    Branch curvature is approximately inverse to length near a fit. The fixed
    scale improves conditioning without changing the feasible domain. Keep the
    general fallback unscaled and never loosen the original gradient target.
    """
    if method != "L-BFGS-B":
        return minimize(fun, x0, jac=jac, method=method, bounds=bounds, options=options)
    scale = np.ones(len(x0))
    scale[:ngroups] = np.sqrt(np.maximum(x0[:ngroups], 1e-4))

    def transformed(values):
        value, gradient = fun(values * scale)
        return value, gradient * scale

    options = dict(options)
    if setting("joint_starts") == "first_verified":
        # Retain more curvature information for the scoped fast-search policy.
        # Bounds, gradient targets, and independent certification stay unchanged.
        options["maxcor"] = 30
    options["gtol"] *= min(1.0, float(scale.min()))
    result = minimize(
        transformed,
        x0 / scale,
        jac=jac,
        method=method,
        bounds=[(lower / s, upper / s) for (lower, upper), s in zip(bounds, scale)],
        options=options,
    )
    result.x *= scale
    result.jac /= scale
    # This unused approximation is in solver coordinates, not branch units.
    result.pop("hess_inv", None)
    return result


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
    start_policy = setting("joint_starts")
    if start_policy not in {"all", "first_verified"}:
        raise ToytreeError("TOYTREE_JOINT_STARTS must be 'all' or 'first_verified'.")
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
            fit = _joint_minimize(
                evaluate,
                stage_start,
                ngroups=ngroups,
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
        # This opt-in search policy retains verification and fallback, but
        # does not compare local optima from remaining deterministic starts.
        if start_policy == "first_verified":
            break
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
