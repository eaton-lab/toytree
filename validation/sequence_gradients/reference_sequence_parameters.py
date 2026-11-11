"""Selected K80/HKY85 parameter coordinates and verified joint optimization."""

import warnings
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import softmax

from toytree.utils import ToytreeError

from .nucleotide_model import NucleotideModel


class ModelCoordinates:
    """Map identifiable model parameters to finite optimizer coordinates."""

    def __init__(self, model, selected, kappa_bounds, min_frequency):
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
        allowed = (
            {"kappa"}
            if model.name == "K80"
            else {"kappa", "base_frequencies"}
            if model.name == "HKY85"
            else set()
        )
        if set(selected) - allowed:
            raise ToytreeError(
                "Selected parameters require K80 (kappa) or HKY85 "
                "(kappa, base_frequencies)."
            )
        self.model = model
        self.selected = selected
        self.bounds, self.starts, self.neutral = [], [], []
        self.initial_kappa = (
            float(model._rates[1] / model._rates[0])
            if model.name in ("K80", "HKY85")
            else None
        )
        self.kbounds = (np.nan, np.nan)
        self.floor = 0.0
        if "kappa" in selected:
            try:
                if len(kappa_bounds) != 2 or any(
                    isinstance(v, (bool, np.bool_)) for v in kappa_bounds
                ):
                    raise ValueError
                lo, hi = map(float, kappa_bounds)
            except (TypeError, ValueError) as exc:
                raise ToytreeError(
                    "kappa_bounds requires two positive increasing numbers."
                ) from exc
            if (
                not 0 < lo < hi < np.inf
                or not lo <= self.initial_kappa <= hi
                or not np.log(lo) < np.log(hi)
            ):
                raise ToytreeError(
                    "Invalid kappa_bounds or starting kappa outside bounds."
                )
            self.kbounds = (lo, hi)
            self.bounds.append((np.log(lo), np.log(hi)))
            self.starts.append(np.log(self.initial_kappa))
            self.neutral.append(np.log(2) if lo <= 2 <= hi else self.starts[-1])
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
        self.starts = np.array(self.starts)
        self.neutral = np.array(self.neutral)

    @lru_cache(maxsize=16)
    def _decode(self, values):
        offset = int("kappa" in self.selected)
        kappa = float(np.exp(values[0])) if offset else self.initial_kappa
        frequencies = self.model._pi
        if "base_frequencies" in self.selected:
            frequencies = self.floor + (1 - 4 * self.floor) * softmax(
                [*values[offset:], 0.0]
            )
        kwargs = dict(kappa=kappa)
        if self.model.name == "HKY85":
            kwargs["base_frequencies"] = frequencies
        return NucleotideModel(self.model.name, **kwargs)

    def decode(self, values):
        """Reuse only exact model coordinates in a bounded cache."""
        if not self.selected:
            return self.model
        return self._decode(tuple(float(v) for v in values))

    def table(self, fitted, flat):
        """Report model parameters in their natural scientific units."""
        rows = []
        if self.initial_kappa is not None:
            value = fitted._rates[1] / fitted._rates[0]
            estimated = "kappa" in self.selected
            lo, hi = self.kbounds
            rows.append(
                dict(
                    parameter="kappa",
                    initial=self.initial_kappa,
                    fitted=value,
                    estimated=estimated,
                    lower=lo,
                    upper=hi,
                    at_bound=estimated
                    and (value <= lo * (1 + 1e-5) or value >= hi * (1 - 1e-5)),
                    locally_flat=bool(flat[0]) if estimated else False,
                )
            )
        offset = int("kappa" in self.selected)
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
                    locally_flat=bool(any(flat[offset:])) if estimated else False,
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
