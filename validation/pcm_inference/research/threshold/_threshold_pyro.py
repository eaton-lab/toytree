"""Private differentiable Brownian threshold adapter for the generic NUTS runner.

Terminal liabilities are integrated analytically conditional on their parents.
The remaining Gaussian tree density is evaluated in O(nodes) storage/work per
evaluation. Observed internal liabilities use interval transformations with
Jacobians. This is the existing threshold posterior, without adaptive pruning
quadrature, a logistic approximation, or a dense tip covariance factorization.
"""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.pcm.src._shared._bayesian_nuts import NUTSTarget, optional_pyro, sample_nuts
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold._threshold_sampler import TruncatedNormal, _initial_state
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _summarize
from toytree.utils import ToytreeError

VERSION = "threshold-pyro-collapsed-tips-v1"


def normal_log_interval(lower, width):
    """Differentiable log Normal mass on a finite standardized interval.

    lower and width are finite tensors with positive width. Tail subtraction
    uses reflected log CDFs and expm1. Very narrow intervals instead integrate
    the density with a fixed eight-point Gauss-Legendre rule: this avoids losing
    the original width by subtracting nearly equal CDFs. The switch is limited
    to width * (1 + abs(lower)) < .01, where this smooth integrand is resolved
    far beyond float64 precision. Tests compare values and gradients against
    independent scalar integration, including extreme tails and tiny widths.
    """
    _, torch = optional_pyro()
    lower, width = torch.broadcast_tensors(lower, width)
    answer = torch.empty_like(lower)
    narrow = width * (1 + lower.abs()) < 0.01
    if narrow.any():
        nodes, weights = np.polynomial.legendre.leggauss(8)
        fractions = torch.as_tensor((nodes + 1) / 2, dtype=torch.float64)
        masses = torch.as_tensor(weights / 2, dtype=torch.float64)
        points = lower[narrow, None] + width[narrow, None] * fractions
        answer[narrow] = (
            width[narrow].log()
            + torch.logsumexp(masses.log() - 0.5 * points.square(), dim=-1)
            - 0.5 * np.log(2 * np.pi)
        )
    wide = ~narrow
    if wide.any():
        a, b = lower[wide], lower[wide] + width[wide]
        # Reflect positive tails before subtracting. Evaluate only the chosen
        # branch, so infinities from an unused calculation cannot poison AD.
        reflected = a >= 0
        left = torch.where(reflected, -b, a)
        right = torch.where(reflected, -a, b)
        high, low = torch.special.log_ndtr(right), torch.special.log_ndtr(left)
        answer[wide] = high + torch.log(-torch.expm1(low - high))
    return answer


class ThresholdNUTSAdapter:
    """Translate the shared threshold contract into unconstrained tensor blocks.

    The generic backend sees only gap_coordinates and liability_coordinates.
    Fixed diffusion one, first cut zero, proper priors, label order, missing
    observations and exact zero-edge contraction come from ThresholdTreeModel.
    Positive branches enter in the same squared-liability/time units as Gibbs.
    Both binary/fixed-cut and estimated-cut models are supported. The root may
    be fixed or have a proper Normal prior; even an observed fixed root with
    moving cutpoints has an explicit smooth gap transform, described below.
    """

    def __init__(self, model):
        if not isinstance(model, ThresholdTreeModel) or getattr(model, "is_ou", False):
            raise TypeError(
                "The archived Pyro adapter supports BM threshold models only."
            )
        _, self.torch = optional_pyro()
        self.model = model
        # Retain every group containing an original internal node, including
        # a terminal group formed by contracting zero-length descendants.
        self.kept = np.unique(model.node_groups[model.tree.ntips :])
        self.free = (
            self.kept[self.kept != model.root]
            if model.root_fixed is not None
            else self.kept.copy()
        )
        self.leaves = np.setdiff1d(np.arange(model.ngroups), self.kept)
        self.observed_leaves = self.leaves[model.observed[self.leaves] >= 0]
        self.lookup = {int(group): i for i, group in enumerate(self.kept)}
        self.free_lookup = {int(group): i for i, group in enumerate(self.free)}
        variance = np.zeros(model.ngroups)
        variance[model.root] = (
            model.priors["root_sd"] ** 2 if model.root_fixed is None else 0
        )
        for group in model.preorder[1:]:
            variance[group] = variance[model.parent[group]] + model.incoming_time[group]
        self.scales = np.sqrt(variance)
        if not np.isfinite(self.scales).all() or np.any(self.scales[self.free] <= 0):
            raise ToytreeError(
                "Liability scales are not representable; rescale branch units."
            )
        self.center = (
            model.priors["root_mean"] if model.root_fixed is None else model.root_fixed
        )
        self.root_category = int(model.observed[model.root])
        self.constrained_gaps = bool(
            model.free_thresholds
            and model.root_fixed is not None
            and self.root_category >= 1
            and model.root_fixed > 0
        )
        shapes = {}
        if model.free_thresholds:
            shapes["gap_coordinates"] = (model.nstates - 2,)
        if len(self.free):
            shapes["liability_coordinates"] = (len(self.free),)
        self.target = NUTSTarget(
            self.potential,
            self.initialize,
            shapes,
            dict(
                adapter=VERSION,
                fingerprint=model.fingerprint,
                state_labels=model.labels,
                prior=model.priors,
                retained_groups=self.kept.tolist(),
                marginalized_terminal_groups=self.leaves.tolist(),
            ),
        )

    def tensor(self, value):
        """Create CPU float64 constants without changing global torch defaults."""
        return self.torch.as_tensor(value, dtype=self.torch.float64)

    def gap_transform(self, coordinates):
        """Map unconstrained gaps, including fixed-root observation constraints.

        If a positive fixed root occupies category r, the first r-1 gaps must
        sum to less than the root. Stick breaking imposes that simplex; the
        next gap must exceed the remaining distance to the root. Remaining
        gaps are unrestricted. Jacobians are for *log gaps*, because their
        prior is Normal in those coordinates. Boundaries have zero prior mass.
        """
        torch, model = self.torch, self.model
        if not model.free_thresholds:
            return self.tensor([]), self.tensor(0.0)
        if not self.constrained_gaps:
            return coordinates, coordinates.sum() * 0
        remaining = self.tensor(model.root_fixed)
        count = self.root_category - 1
        logs, jacobian = [], coordinates.sum() * 0
        for index, value in enumerate(coordinates.unbind(-1)):
            if index < count:
                logs.append(remaining.log() + torch.nn.functional.logsigmoid(value))
                remaining = remaining * torch.sigmoid(-value)
                jacobian = jacobian + torch.nn.functional.logsigmoid(-value)
            elif index == count:
                log_gap = torch.logaddexp(remaining.log(), value)
                logs.append(log_gap)
                jacobian = jacobian + value - log_gap
            else:
                logs.append(value)
        return torch.stack(logs, dim=-1), jacobian

    def decode(self, position):
        """Return log gaps, cuts, kept liabilities and log transformation Jacobian.

        Supports one position or leading draw dimensions. Missing terminal
        liabilities need no coordinates: their transition density integrates
        to one. Internal observations use softplus for a half line and logistic
        coordinates for a finite interval, always adding the exact Jacobian.
        """
        torch, model = self.torch, self.model
        logs, jacobian = self.gap_transform(position.get("gap_coordinates"))
        if model.free_thresholds:
            zero = torch.zeros(logs.shape[:-1] + (1,), dtype=torch.float64)
            cuts = torch.cat((zero, logs.exp().cumsum(-1)), dim=-1)
        else:
            cuts = self.tensor(model.fixed_thresholds)
        values = []
        coordinates = position.get("liability_coordinates")
        for group in self.kept:
            if group == model.root and model.root_fixed is not None:
                value = cuts[..., 0] * 0 + model.root_fixed
            else:
                u = coordinates[..., self.free_lookup[group]]
                state, scale = model.observed[group], self.scales[group]
                if state < 0:
                    value = self.center + scale * u
                    jacobian = jacobian + np.log(scale)
                elif state in (0, model.nstates - 1):
                    distance = scale * torch.nn.functional.softplus(u)
                    value = -distance if state == 0 else cuts[..., -1] + distance
                    jacobian = (
                        jacobian + np.log(scale) + torch.nn.functional.logsigmoid(u)
                    )
                else:
                    width = (
                        logs[..., state - 1].exp()
                        if model.free_thresholds
                        else cuts[state] - cuts[state - 1]
                    )
                    value = cuts[..., state - 1] + width * torch.sigmoid(u)
                    jacobian = (
                        jacobian
                        + width.log()
                        + torch.nn.functional.logsigmoid(u)
                        + torch.nn.functional.logsigmoid(-u)
                    )
            values.append(value)
        # Broadcast constant fixed-root values to the leading draw dimensions.
        values = torch.stack(torch.broadcast_tensors(*values), dim=-1)
        return logs, cuts, values, jacobian

    def potential(self, position):
        """Negative joint density of retained liabilities and observed tip states."""
        torch, model = self.torch, self.model
        logs, cuts, values, jacobian = self.decode(position)
        density = jacobian
        if model.free_thresholds:
            density = density + torch.distributions.Normal(
                self.tensor(model.priors["log_gap_mean"]),
                self.tensor(model.priors["log_gap_sd"]),
            ).log_prob(logs).sum(-1)
        if model.root_fixed is None:
            density = density + torch.distributions.Normal(
                self.tensor(model.priors["root_mean"]),
                self.tensor(model.priors["root_sd"]),
            ).log_prob(values[..., self.lookup[model.root]])
        internal = self.kept[self.kept != model.root]
        if len(internal):
            children = [self.lookup[g] for g in internal]
            parents = [self.lookup[model.parent[g]] for g in internal]
            density = density + torch.distributions.Normal(
                values[..., parents],
                self.tensor(np.sqrt(model.incoming_time[internal])),
            ).log_prob(values[..., children]).sum(-1)
        # Group by category so infinite interval endpoints are never included
        # in arithmetic whose unused derivative could be NaN.
        for state in range(model.nstates):
            groups = self.observed_leaves[model.observed[self.observed_leaves] == state]
            if not len(groups):
                continue
            means = values[..., [self.lookup[model.parent[g]] for g in groups]]
            sd = self.tensor(np.sqrt(model.incoming_time[groups]))
            if state == 0:
                terms = torch.special.log_ndtr(-means / sd)
            elif state == model.nstates - 1:
                terms = torch.special.log_ndtr((means - cuts[..., -1, None]) / sd)
            else:
                width = (
                    logs[..., state - 1, None].exp()
                    if model.free_thresholds
                    else cuts[state] - cuts[state - 1]
                )
                terms = normal_log_interval(
                    (cuts[..., state - 1, None] - means) / sd, width / sd
                )
            density = density + terms.sum(-1)
        return -density

    def initialize(self, rng):
        """Map dispersed feasible host-model starts into unconstrained coordinates."""
        model = self.model
        values, logs, cuts = _initial_state(model, TruncatedNormal(rng))
        position = {}
        if model.free_thresholds:
            coordinates = logs.copy()
            if self.constrained_gaps:
                remaining, count = model.root_fixed, self.root_category - 1
                for index, gap in enumerate(np.exp(logs)):
                    if index < count:
                        coordinates[index] = np.log(gap) - np.log(remaining - gap)
                        remaining -= gap
                    elif index == count:
                        coordinates[index] = np.log(gap - remaining)
            position["gap_coordinates"] = coordinates
        lower, upper = model.intervals(cuts)
        unconstrained = []
        for group in self.free:
            state, value, scale = (
                model.observed[group],
                values[group],
                self.scales[group],
            )
            if state < 0:
                u = (value - self.center) / scale
            elif state in (0, model.nstates - 1):
                distance = (
                    (upper[group] - value) / scale
                    if state == 0
                    else (value - lower[group]) / scale
                )
                u = distance + np.log(-np.expm1(-distance))
            else:
                u = np.log(value - lower[group]) - np.log(upper[group] - value)
            unconstrained.append(u)
        if len(self.free):
            position["liability_coordinates"] = np.asarray(unconstrained)
        return position


@dataclass
class PyroThresholdPosterior:
    """Private adapter result; sampled ancestral liabilities include cut uncertainty.

    Internal nodes joined by zero edges share their liability draws exactly.
    Category probabilities average sampled category indicators, so their MCSE
    must be assessed as for other posterior functions. They are not conditional
    pruning probabilities. Incomplete execution withholds summary and ancestral.
    """

    complete: bool
    converged: bool
    state_labels: tuple
    nodes: tuple
    log_gap_draws: np.ndarray = field(repr=False)
    threshold_draws: np.ndarray = field(repr=False)
    liability_draws: np.ndarray = field(repr=False)
    probability_draws: np.ndarray = field(repr=False)
    summary: pd.DataFrame = field(repr=False)
    ancestral: pd.DataFrame = field(repr=False)
    backend: object = field(repr=False)


def sample_threshold_nuts(model, **controls):
    """Fit the existing threshold model through the private optional NUTS runner.

    model is a validated ThresholdTreeModel; controls are exactly sample_nuts
    controls (num_samples excludes warmup_steps). No public fitter API changes.
    Returns sampled cutpoints and internal liabilities in original node order,
    categorical probabilities in state_labels order, and the generic backend
    result. Both parameter and ancestral-liability mixing affect converged.
    This exploratory adapter currently materializes its decoded draw arrays;
    the runner's memory limit covers unconstrained draws only.
    """
    adapter = ThresholdNUTSAdapter(model)
    result = sample_nuts(adapter.target, **controls)
    chains, draws = result.settings["num_chains"], result.settings["num_samples"]
    nodes = tuple(range(model.tree.ntips, model.tree.nnodes))
    logs = np.full(
        (chains, draws, model.nstates - 2 if model.free_thresholds else 0), np.nan
    )
    cuts = np.full((chains, draws, model.nstates - 1), np.nan)
    liabilities = np.full((chains, draws, len(nodes)), np.nan)
    probabilities = np.full(liabilities.shape + (model.nstates,), np.nan)
    for chain, row in result.chains.iterrows():
        retained = int(row.retained)
        if not retained:
            continue
        position = {
            name: adapter.tensor(value[chain, :retained])
            for name, value in result.draws.items()
        }
        with adapter.torch.no_grad():
            lg, ct, latent, _ = adapter.decode(position)
        logs[chain, :retained] = lg.numpy()
        cuts[chain, :retained] = ct.numpy()
        for index, node in enumerate(nodes):
            group = model.node_groups[node]
            value = latent[..., adapter.lookup[group]].numpy()
            liabilities[chain, :retained, index] = value
            states = (value[..., None] >= cuts[chain, :retained]).sum(-1)
            probabilities[chain, :retained, index] = np.eye(model.nstates)[states]
    summary, ancestral = pd.DataFrame(), pd.DataFrame()
    converged = result.converged
    if result.complete:
        rows = {
            f"log_gap[{i}]": _summarize(logs[:, :, i], False, True)
            for i in range(logs.shape[-1])
        }
        rows.update(
            {
                f"threshold[{i}]": _summarize(
                    cuts[:, :, i], i == 0 or not model.free_thresholds, True
                )
                for i in range(cuts.shape[-1])
            }
        )
        for index, node in enumerate(nodes):
            fixed = (
                model.root_fixed is not None and model.node_groups[node] == model.root
            )
            rows[f"liability[{node}]"] = _summarize(
                liabilities[:, :, index], fixed, True
            )
        summary = pd.DataFrame.from_dict(rows, orient="index")
        converged = bool(converged and summary.status.isin(["passed", "fixed"]).all())
        ancestral = pd.DataFrame(
            dict(
                mean=liabilities.mean((0, 1)),
                sd=liabilities.std((0, 1), ddof=1),
                probabilities=list(map(tuple, probabilities.mean((0, 1)))),
            ),
            index=pd.Index(nodes, name="idx"),
        )
    return PyroThresholdPosterior(
        result.complete,
        converged,
        model.labels,
        nodes,
        logs,
        cuts,
        liabilities,
        probabilities,
        summary,
        ancestral,
        result,
    )
