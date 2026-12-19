"""Affine Gaussian liabilities for homogeneous and supplied-regime OU thresholds.

The inherited BM class supplies validated observations and exact zero-edge groups.
OU replaces its numerical conditionals and density; no BM translation identity is
used. All quantities are in identified liability units (diffusion variance one).
"""

import hashlib
import json
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.pcm.src._shared._inference_utils import align_series
from toytree.pcm.src._shared.validation import (
    validate_finite_float,
    validate_state_labels,
)
from toytree.pcm.src.threshold._threshold_model import (
    ThresholdTreeModel,
    cuts_from_log_gaps,
)
from toytree.utils import ToytreeError

OU_PRIOR_VERSION = "threshold-ou-v1"
_BASE_PRIORS = {"root_mean", "root_sd", "log_gap_mean", "log_gap_sd"}
_OU_PRIORS = {"log_alpha_mean", "log_alpha_sd", "optimum_mean", "optimum_sd"}


def affine_ou(alpha, duration):
    """Return attenuation, optimum weight and innovation variance at sigma2=1.

    This also defines the exact BM and zero-duration limits. Dividing by alpha
    before multiplying by one half avoids overflowing 2*alpha for large rates.
    """
    alpha, duration = np.broadcast_arrays(
        np.asarray(alpha, dtype=float), np.asarray(duration, dtype=float)
    )
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        at = alpha * duration
        a = np.exp(-at)
        d = -np.expm1(-at)
        v = (
            np.divide(
                -np.expm1(-2 * at),
                alpha,
                out=np.array(2 * duration, copy=True),
                where=alpha > 0,
            )
            * 0.5
        )
        # When alpha*t underflows, division cannot recover t; the series can.
        v = np.array(v, copy=True)
        small = at < 1e-5
        z = at[small]
        v[small] = duration[small] * (1 - z + (2 / 3) * z * z - z * z * z / 3)
    return a, d, v


def resolve_regimes(tree, regime, *, needs_root=False):
    """Resolve strict child-edge identities and stable typed regime labels."""
    if regime is None:
        return ("global",), np.zeros(tree.nnodes, dtype=int), None
    if not isinstance(regime, (str, pd.Series)):
        raise ToytreeError("regime must be a feature name or node-labeled Series.")
    series = align_series(tree, regime)
    if series.iloc[:-1].isna().any():
        raise ToytreeError("Every non-root node needs an incoming-edge regime.")
    if needs_root and pd.isna(series.iloc[-1]):
        raise ToytreeError("The optimum root model requires a root regime label.")
    used = series if needs_root else series.iloc[:-1]
    try:
        labels = tuple(
            validate_state_labels(
                pd.unique(used.dropna()).tolist(), len(pd.unique(used.dropna()))
            )
        )
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "Regime labels must be homogeneous strings or integers."
        ) from exc
    if not labels:
        raise ToytreeError("At least one regime is required.")
    codes = np.array(
        [labels.index(x) if not pd.isna(x) and x in labels else -1 for x in series],
        dtype=int,
    )
    # Keep a private copy; later changes to a node feature cannot change the fit.
    return labels, codes, series.copy()


def regime_values(value, labels, name, *, allow_none=False):
    """Broadcast scalars or match a complete label map without positional guesses."""
    if isinstance(value, Mapping):
        try:
            keys = validate_state_labels(list(value), len(labels))
        except (ToytreeError, TypeError, ValueError) as exc:
            raise ToytreeError(
                f"{name} must map exactly the declared, typed regime labels."
            ) from exc
        if set(keys) != set(labels):
            raise ToytreeError(f"{name} must map exactly the declared regime labels.")
        raw = [value[label] for label in labels]
    else:
        raw = [value] * len(labels)
    return tuple(
        None if x is None and allow_none else validate_finite_float(x, name)
        for x in raw
    )


def _positive_sd(value, name):
    value = validate_finite_float(value, name)
    if value <= 0 or not np.isfinite(value * value) or value * value == 0:
        raise ToytreeError(
            f"{name} must have a positive finite representable variance."
        )
    return value


class OUThresholdTreeModel(ThresholdTreeModel):
    """One OU liability with shared alpha and known incoming-edge optima regimes."""

    is_ou = True
    prior_version = OU_PRIOR_VERSION

    def __init__(
        self,
        tree,
        data,
        nstates,
        state_labels=None,
        thresholds=None,
        root_state=None,
        priors=None,
        *,
        root_model=None,
        alpha=None,
        optimum=None,
        regime=None,
    ):
        if root_model is not None and root_model not in ("prior", "optimum"):
            raise ToytreeError("root_model must be None, 'prior', or 'optimum'.")
        if root_state is not None and root_model is not None:
            raise ToytreeError("Use either numeric root_state or root_model, not both.")
        self.root_model = "fixed" if root_state is not None else root_model or "optimum"
        supplied = {} if priors is None else priors
        if not isinstance(supplied, Mapping) or set(supplied) - (
            _BASE_PRIORS | _OU_PRIORS
        ):
            raise ToytreeError("Unknown OU threshold prior keys.")
        # Reuse observation parsing and contractions without changing the BM path.
        super().__init__(
            tree,
            data,
            nstates,
            state_labels,
            thresholds,
            root_state,
            {k: v for k, v in supplied.items() if k in _BASE_PRIORS},
        )
        self.root_input = self.root_fixed
        self.regime_labels, self.regime_codes, self.regime_input = resolve_regimes(
            self.tree, regime, needs_root=self.root_model == "optimum"
        )
        self.root_regime = int(self.regime_codes[-1])
        self.optimum_input = regime_values(
            optimum, self.regime_labels, "optimum", allow_none=True
        )
        self.optimum_free = np.array([v is None for v in self.optimum_input])
        self.alpha_input = (
            None if alpha is None else validate_finite_float(alpha, "alpha")
        )
        if self.alpha_input is not None and self.alpha_input <= 0:
            raise ToytreeError(
                "OU fitting requires alpha > 0; use model='BM' for alpha=0."
            )
        times = np.zeros(self.tree.nnodes)
        for node in self.tree.traverse("preorder"):
            if node.up is not None:
                times[node.idx] = times[node.up.idx] + node.dist
        self.time_scale = float(times.max())
        if not np.isfinite(self.time_scale):
            raise ToytreeError(
                "Root-to-tip durations overflow; rescale branch-time units."
            )
        if self.alpha_input is None and self.time_scale <= 0:
            raise ToytreeError(
                "Estimated alpha requires positive root-to-tip duration."
            )
        self.priors.update(
            log_alpha_mean=(
                validate_finite_float(
                    supplied.get("log_alpha_mean", -np.log(self.time_scale)),
                    "log_alpha_mean",
                )
                if self.alpha_input is None
                else (
                    validate_finite_float(supplied["log_alpha_mean"], "log_alpha_mean")
                    if "log_alpha_mean" in supplied
                    else None
                )
            ),
            log_alpha_sd=_positive_sd(
                supplied.get("log_alpha_sd", 1.0), "log_alpha_sd"
            ),
            optimum_mean=regime_values(
                supplied.get("optimum_mean", 0.0), self.regime_labels, "optimum_mean"
            ),
            optimum_sd=tuple(
                _positive_sd(v, "optimum_sd")
                for v in regime_values(
                    supplied.get("optimum_sd", 2.0), self.regime_labels, "optimum_sd"
                )
            ),
        )
        self.edge_regime = np.array(
            [
                self.regime_codes[n.idx]
                for n in self.tree.traverse("preorder")
                if n.up is not None and n.dist > 0
            ],
            dtype=int,
        )
        self.root_tied = self.root_model == "optimum"
        if self.root_tied:
            self.root_fixed = self.optimum_input[self.root_regime]
            self.colors = [g[g != self.root] for g in self.colors]
        self.alpha = self.alpha_input or float(np.exp(self.priors["log_alpha_mean"]))
        self.optima = np.array(
            [
                m if v is None else v
                for v, m in zip(self.optimum_input, self.priors["optimum_mean"])
            ]
        )
        self.set_process(self.alpha, self.optima)
        if self.root_fixed is not None:
            # Check fixed tied roots using the same support rules as fixed BM roots.
            state = self.observed[self.root]
            if state >= 0 and (
                (
                    self.fixed_thresholds is not None
                    and np.searchsorted(
                        self.fixed_thresholds, self.root_fixed, side="right"
                    )
                    != state
                )
                or (
                    self.free_thresholds
                    and (
                        state == 0
                        and self.root_fixed >= 0
                        or state == 1
                        and self.root_fixed < 0
                        or state > 1
                        and self.root_fixed <= 0
                    )
                )
            ):
                raise ToytreeError(
                    "Root optimum conflicts with its observed category "
                    "through zero edges."
                )
        evidence = dict(
            bm_geometry=self.fingerprint,
            root_model=self.root_model,
            alpha=self.alpha_input,
            optimum=self.optimum_input,
            regime_labels=self.regime_labels,
            regime_codes=self.regime_codes.tolist(),
            has_regime=self.regime_input is not None,
            priors=self.priors,
            prior_version=OU_PRIOR_VERSION,
        )
        self.fingerprint = hashlib.sha256(
            json.dumps(evidence, sort_keys=True).encode()
        ).hexdigest()
        descendant_observation = self.node_states >= 0
        for node in self.tree.traverse("postorder"):
            if node.up is not None:
                descendant_observation[node.up.idx] |= descendant_observation[node.idx]
        for index in np.flatnonzero(self.optimum_free):
            affects_data = any(
                node.dist > 0
                and self.regime_codes[node.idx] == index
                and descendant_observation[node.idx]
                for node in self.tree[:-1]
            )
            affects_root = (
                self.root_tied and index == self.root_regime and self.nobs > 0
            )
            if not (affects_data or affects_root):
                raise ToytreeError(
                    f"Free optimum {self.regime_labels[index]!r} has no influence "
                    "on an observed node; fix it or revise the supplied regimes."
                )
        self.identifiability = self.mean_design_diagnostics()

    def set_process(self, alpha, optima):
        """Update local Gaussian coefficients; each chain owns its mutable copy."""
        if not np.isfinite(alpha) or alpha <= 0 or not np.isfinite(optima).all():
            raise ToytreeError(
                "OU process parameters are nonfinite; " "rescale units or priors."
            )
        self.alpha = float(alpha)
        self.optima = np.array(optima, dtype=float, copy=True)
        self.a, self.d, self.v = affine_ou(self.alpha, self.edge_time)
        if np.any(self.v <= 0) or not np.isfinite(self.v).all():
            raise ToytreeError(
                "OU transition variance is not representable; rescale branch units."
            )
        self.b = self.d * self.optima[self.edge_regime]
        p, c = self.edge_parent, self.edge_child
        scale = np.full(self.ngroups, np.inf)
        np.minimum.at(scale, p, self.v)
        np.minimum.at(scale, c, self.v)
        if self.root_model == "prior":
            scale[self.root] = min(scale[self.root], self.priors["root_sd"] ** 2)
        scale[~np.isfinite(scale)] = 1.0
        wp, wc = scale[p] / self.v, scale[c] / self.v
        self.neighbor_row = np.r_[p, c]
        self.neighbor_column = np.r_[c, p]
        self.neighbor_weight = np.r_[wp * self.a, wc * self.a]
        # Empty-edge bincounts default to integers. Keep real weights so a
        # contracted all-zero tree retains fractional root-prior contributions.
        self.total_weight = np.bincount(
            np.r_[p, c], weights=np.r_[wp * self.a**2, wc], minlength=self.ngroups
        ).astype(float, copy=False)
        self.linear_weight = np.bincount(
            np.r_[p, c],
            weights=np.r_[-wp * self.a * self.b, wc * self.b],
            minlength=self.ngroups,
        ).astype(float, copy=False)
        self.prior_weight = np.zeros(self.ngroups)
        if self.root_model == "prior":
            weight = scale[self.root] / self.priors["root_sd"] ** 2
            self.total_weight[self.root] += weight
            self.linear_weight[self.root] += weight * self.priors["root_mean"]
            self.prior_weight[self.root] = weight
        self.conditional_sd = np.sqrt(
            np.divide(
                scale,
                self.total_weight,
                out=np.zeros_like(scale),
                where=self.total_weight > 0,
            )
        )
        if self.root_model != "prior":
            self.conditional_sd[self.root] = 0.0

    def conditional_means(self, values):
        result = (
            np.bincount(
                self.neighbor_row,
                weights=self.neighbor_weight * values[self.neighbor_column],
                minlength=self.ngroups,
            )
            + self.linear_weight
        )
        result = np.divide(
            result,
            self.total_weight,
            out=np.zeros_like(result),
            where=self.total_weight > 0,
        )
        if self.root_tied:
            result[self.root] = self.optima[self.root_regime]
        elif self.root_fixed is not None:
            result[self.root] = self.root_fixed
        return result

    def optimum_conditional(self, index, values, cuts):
        """Return a Normal optimum conditional, truncated only at a tied root.

        Substitution of the tied root introduces coefficients into every outgoing
        root-group edge, including edges belonging to a different regime.
        """
        coef = self.d * (self.edge_regime == index)
        if self.root_tied and index == self.root_regime:
            coef = coef + self.a * (self.edge_parent == self.root)
        residual = values[self.edge_child] - self.a * values[self.edge_parent] - self.b
        target = residual + coef * self.optima[index]
        sd = self.priors["optimum_sd"][index]
        # Normalize by the smallest contributing variance to avoid huge precision.
        nonzero = coef != 0
        scale = min(sd * sd, float(self.v[nonzero].min()) if nonzero.any() else sd * sd)
        precision = scale / (sd * sd) + np.sum(coef * coef * (scale / self.v))
        linear = self.priors["optimum_mean"][index] * scale / (sd * sd) + np.sum(
            coef * target * (scale / self.v)
        )
        lower, upper = -np.inf, np.inf
        if self.root_tied and index == self.root_regime:
            bounds = self.intervals(cuts)
            lower, upper = bounds[0][self.root], bounds[1][self.root]
        return linear / precision, np.sqrt(scale) / np.sqrt(precision), lower, upper

    def joint_log_density(self, values, log_gaps):
        cuts = (
            cuts_from_log_gaps(log_gaps)
            if self.free_thresholds
            else self.fixed_thresholds
        )
        lower, upper = self.intervals(cuts)
        if np.any(values < lower) or np.any(values >= upper):
            return -np.inf
        if self.root_tied and values[self.root] != self.optima[self.root_regime]:
            return -np.inf
        if self.root_fixed is not None and values[self.root] != self.root_fixed:
            return -np.inf
        z = (
            values[self.edge_child] - self.a * values[self.edge_parent] - self.b
        ) / np.sqrt(self.v)
        density = -0.5 * np.sum(np.log(2 * np.pi) + np.log(self.v) + z * z)

        def normal_log(x, mean, sd):
            return -0.5 * np.sum(
                np.log(2 * np.pi) + 2 * np.log(sd) + ((x - mean) / sd) ** 2
            )

        if self.root_model == "prior":
            density += normal_log(
                values[self.root], self.priors["root_mean"], self.priors["root_sd"]
            )
        free = self.optimum_free
        density += normal_log(
            self.optima[free],
            np.asarray(self.priors["optimum_mean"])[free],
            np.asarray(self.priors["optimum_sd"])[free],
        )
        if self.alpha_input is None:
            density += normal_log(
                np.log(self.alpha),
                self.priors["log_alpha_mean"],
                self.priors["log_alpha_sd"],
            )
        if self.free_thresholds:
            density += normal_log(
                log_gaps,
                np.asarray(self.priors["log_gap_mean"]),
                np.asarray(self.priors["log_gap_sd"]),
            )
        return float(density)

    def mean_design_diagnostics(self):
        """Inspect conditional mean rank at the fixed or prior-median alpha."""
        columns = [
            f"optimum[{x!r}]"
            for x, free in zip(self.regime_labels, self.optimum_free)
            if free
        ]
        active = np.flatnonzero(self.optimum_free)
        free_root = self.root_model == "prior"
        if free_root:
            columns.append("root_liability")
        design = np.zeros((self.tree.nnodes, len(columns)))
        if free_root:
            design[-1, -1] = 1
        if self.root_tied and self.optimum_free[self.root_regime]:
            design[-1, list(active).index(self.root_regime)] = 1
        for node in self.tree.traverse("preorder"):
            if node.up is None:
                continue
            a, d, _ = affine_ou(self.alpha, np.array([node.dist]))
            design[node.idx] = a[0] * design[node.up.idx]
            if self.regime_codes[node.idx] in active:
                design[node.idx, list(active).index(self.regime_codes[node.idx])] += d[
                    0
                ]
        design = design[self.node_states >= 0]
        if design.size:
            # A thin SVD avoids allocating a node-by-node matrix. When there
            # are fewer observations than parameters, the full matrix is small.
            _, singular, right = np.linalg.svd(
                design, full_matrices=design.shape[0] < design.shape[1]
            )
            tolerance = singular.max() * max(design.shape) * np.finfo(float).eps
            rank = int(np.sum(singular > tolerance))
        else:
            singular, right, rank = np.array([]), np.eye(len(columns)), 0
        return dict(
            kind="conditional_mean_design",
            alpha=self.alpha,
            columns=tuple(columns),
            rank=rank,
            ncolumns=len(columns),
            singular_values=tuple(singular),
            rank_deficient=rank < len(columns),
            null_combinations=tuple(tuple(row) for row in right[rank:]),
            note="Full rank does not establish identification from categories; "
            "inspect prior sensitivity.",
        )
