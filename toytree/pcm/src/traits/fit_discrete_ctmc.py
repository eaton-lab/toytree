#!/usr/bin/env python

"""Fit direct-Q discrete Markov models to traits using maximum likelihood.

The off-diagonal entries of Q are parameterized directly under ER, SYM, and
ARD constraints. Stationary frequencies are derived from Q and are separate
from the root-state prior used by Felsenstein's pruning algorithm.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.special import logsumexp

# from loguru import logger
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._inference_utils import align_series, validate_tree
from toytree.pcm.src.sim._utils import validate_positive_int, validate_state_labels
from toytree.pcm.src.sim.sim_discrete import MarkovModel
from toytree.pcm.src.traits.aic_table import PCMModelResult
from toytree.utils.src.exceptions import ToytreeError

__all__ = [
    "PCMDiscreteCTMCFitResult",
    # "DiscreteMarkovModelFit",
    "fit_discrete_ctmc",
    "infer_ancestral_states_discrete_ctmc",
]


@dataclass
class PCMDiscreteCTMCFitResult(PCMModelResult):
    """Container for fitted discrete CTMC parameters and likelihood results.

    Parameters
    ----------
    nstates : int
        Number of modeled discrete states.
    model : str
        Fitted model name, such as ``"ER"``, ``"SYM"``, or ``"ARD"``.
    relative_rates : numpy.ndarray
        Estimated relative-rate matrix.
    state_frequencies : numpy.ndarray or None
        Unique stationary frequencies derived from Q, if they exist.
    root_prior : numpy.ndarray
        Root-state prior used to compute the likelihood.
    state_labels : tuple
        State labels in Q-matrix order.
    qmatrix : numpy.ndarray
        Instantaneous transition-rate matrix.
    log_likelihood : float
        Maximized model log-likelihood.
    nparams : int
        Number of estimated model parameters.
    fixed_rates : numpy.ndarray or None, default=None
        Fixed relative-rate matrix used for custom models, if provided.
    """

    nstates: int
    model: str
    relative_rates: np.ndarray
    state_frequencies: Optional[np.ndarray]
    root_prior: np.ndarray
    state_labels: tuple
    qmatrix: np.ndarray
    log_likelihood: float
    nparams: int
    fixed_rates: Optional[np.ndarray] = None
    converged: bool = True
    optimizer_message: str = ""
    optimizer_nit: int = 0
    optimizer_nfev: int = 0
    boundary: bool = False
    nobs: int = 0

    def __repr__(self) -> str:
        """Return a concise model-fit summary."""

        def _fmt_arr(arr: Optional[np.ndarray]) -> str:
            if arr is None:
                return "None"
            arr = np.asarray(arr)
            if arr.ndim == 1:
                preview = ", ".join(f"{v:.4g}" for v in arr[:4])
                tail = "..." if arr.size > 4 else ""
                return f"[{preview}{tail}]"
            shape = "x".join(str(i) for i in arr.shape)
            return f"<array {shape}>"

        return (
            "PCMDiscreteCTMCFitResult(\n"
            f"  model={self.model}, nstates={self.nstates}, nparams={self.nparams}\n"
            f"  log_likelihood={self.log_likelihood:.6g}\n"
            f"  state_frequencies={_fmt_arr(self.state_frequencies)}\n"
            f"  root_prior={_fmt_arr(self.root_prior)}\n"
            f"  relative_rates={_fmt_arr(self.relative_rates)}\n"
            f"  qmatrix={_fmt_arr(self.qmatrix)}\n"
            f"  fixed_rates={_fmt_arr(self.fixed_rates)}\n"
            ")"
        )


class DiscreteMarkovModelFit:
    """Fit a discrete Markov model (ER, SYM, ARD) using ML.

    The model uses the same direct-Q parameterization as the simulator
    (see :class:`MarkovModel`) and computes likelihoods using
    Felsenstein's pruning algorithm on a fixed tree.

    Parameters
    ----------
    tree: ToyTree
        Tree with branch lengths in the same time units as rates.
    data: str or pandas.Series
        A single trait as a feature name on the tree, or a Series.
        Values are categorical states or NaN for missing.
    nstates: int
        Number of discrete states (must be >= the number observed).
    model: str
        One of "ER", "SYM", "ARD".
    fixed_rates: Optional[np.ndarray]
        Optional (nstates x nstates) matrix of fixed off-diagonal rates.
        Use np.nan for entries to estimate. Diagonal is ignored.
    root_prior: Optional[np.ndarray]
        Optional prior for the root state. This is separate from the Q
        parameterization and its derived stationary frequencies, but it enters
        the likelihood and can therefore affect fitted rate estimates. If
        None, uses the unique stationary distribution implied by Q.
    rate_scalar: float
        Scalar applied to Q construction only in fixed-rate workflows
        (i.e., when fixed_rates specifies at least one fixed
        off-diagonal entry). For free-rate fitting this must be 1.0.
    """

    def __init__(
        self,
        tree,
        data: Union[str, pd.Series],
        nstates: int,
        model: str,
        fixed_rates: Optional[np.ndarray] = None,
        root_prior: Optional[np.ndarray] = None,
        rate_scalar: float = 1.0,
        state_names: Optional[Sequence[Any]] = None,
    ) -> None:
        self.tree = validate_tree(tree)
        self.nstates = validate_positive_int(nstates, "nstates")
        if self.nstates < 2:
            raise ToytreeError("nstates must be at least 2.")
        if state_names is None and isinstance(data, pd.Series):
            state_names = data.attrs.get("state_names")
        self._entered_state_names = (
            None
            if state_names is None
            else validate_state_labels(state_names, self.nstates)
        )
        self.data = self._coerce_data(data)
        self.model = model.upper()
        self.rate_scalar = rate_scalar

        if self.model not in {"ER", "SYM", "ARD"}:
            raise ToytreeError("model must be one of 'ER', 'SYM', 'ARD'")

        self.tip_labels = self.tree.get_tip_labels()
        if self.data.shape[0] != self.tree.nnodes:
            raise ToytreeError("data must be tree.nnodes in size")
        self.state_labels, self.state_map = self._build_state_map()
        self._validate_nstates()

        self.fixed_rates = self._coerce_fixed_rates(fixed_rates)
        self._validate_rate_scalar_usage()
        self.root_prior = self._coerce_root_prior(root_prior)
        self.tip_states = self._encode_tip_states()
        self.state_names = self._build_state_names()
        self._rate_param_info = self._build_rate_parameterization()

    def _coerce_data(self, data: Union[str, pd.Series]) -> pd.Series:
        """Ensure data are a single-trait Series in node index order."""
        return align_series(self.tree, data)

    def _build_state_map(self) -> Tuple[List[object], Dict[object, int]]:
        """Build a map from observed categorical states to integer indices."""
        observed = pd.unique(self.data.values)
        observed = [val for val in observed if pd.notna(val)]
        if self._entered_state_names is None:
            try:
                state_labels = sorted(observed)
            except TypeError as exc:
                raise ToytreeError(
                    "observed states must be all strings or all integers."
                ) from exc
        else:
            state_labels = list(self._entered_state_names)
            missing = [state for state in observed if state not in state_labels]
            if missing:
                raise ToytreeError(
                    f"observed states are absent from state_names: {missing!r}."
                )
        state_map = {state: idx for idx, state in enumerate(state_labels)}
        return state_labels, state_map

    def _build_state_names(self) -> List[object]:
        """Return state labels for all nstates (including unobserved)."""
        if self._entered_state_names is not None:
            return list(self._entered_state_names)
        names = list(self.state_labels)
        if len(names) < self.nstates:
            names.extend(range(len(names), self.nstates))
        return names

    def _validate_nstates(self) -> None:
        """Ensure nstates is consistent with observed states."""
        if self.nstates < len(self.state_map):
            raise ToytreeError(f"nstates={self.nstates} is less than observed states")

    def _coerce_fixed_rates(self, fixed_rates: Optional[np.ndarray]) -> np.ndarray:
        """Normalize fixed rate matrix and validate shape."""
        if fixed_rates is None:
            fixed_rates = np.full((self.nstates, self.nstates), np.nan)
        fixed_rates = np.array(fixed_rates, dtype=float)
        if fixed_rates.shape != (self.nstates, self.nstates):
            raise ToytreeError("fixed_rates must be shape (nstates, nstates)")
        np.fill_diagonal(fixed_rates, 0.0)
        entered = fixed_rates[~np.isnan(fixed_rates)]
        if np.any(~np.isfinite(entered)) or np.any(entered < 0.0):
            raise ToytreeError(
                "fixed_rates must contain non-negative numeric values or np.nan"
            )
        if self.model in {"ER", "SYM"}:
            # Symmetric models require each mirrored pair to be specified
            # together (both fixed or both NaN), and fixed values must match.
            for i in range(self.nstates):
                for j in range(i + 1, self.nstates):
                    a = fixed_rates[i, j]
                    b = fixed_rates[j, i]
                    a_nan = np.isnan(a)
                    b_nan = np.isnan(b)
                    if a_nan != b_nan:
                        raise ToytreeError(
                            "fixed_rates must specify symmetric pairs for ER "
                            "and SYM models (both directions fixed or both NaN)"
                        )
                    if (not a_nan) and (not np.isclose(a, b, rtol=1e-5, atol=1e-8)):
                        raise ToytreeError(
                            "fixed_rates must be symmetric for ER and SYM models"
                        )
        return fixed_rates

    def _validate_rate_scalar_usage(self) -> None:
        """Allow non-default rate_scalar only when at least one rate is fixed."""
        if np.isclose(self.rate_scalar, 1.0):
            return
        offdiag = ~np.eye(self.nstates, dtype=bool)
        has_fixed_rate = np.any(~np.isnan(self.fixed_rates[offdiag]))
        if not has_fixed_rate:
            raise ToytreeError(
                "rate_scalar is only allowed in fixed-rate workflows. "
                "Set fixed_rates with at least one fixed off-diagonal entry, "
                "or use rate_scalar=1.0."
            )

    def _coerce_root_prior(
        self, root_prior: Optional[np.ndarray]
    ) -> Optional[np.ndarray]:
        """Validate optional root prior vector."""
        if root_prior is None:
            return None
        root_prior = np.array(root_prior, dtype=float)
        if root_prior.shape != (self.nstates,):
            raise ToytreeError("root_prior must have length nstates")
        if np.any(~np.isfinite(root_prior)) or np.any(root_prior < 0.0):
            raise ToytreeError("root_prior must contain finite non-negative values")
        if not np.isclose(root_prior.sum(), 1.0):
            raise ToytreeError("root_prior must sum to 1")
        return root_prior

    def _encode_tip_states(self) -> np.ndarray:
        """Convert tip data to integer state codes with NaN for missing."""
        tip_states = self.data.copy()
        for state, idx in self.state_map.items():
            tip_states[tip_states == state] = idx
        return tip_states.astype(float).to_numpy()

    def _build_rate_parameterization(self) -> Dict[str, object]:
        """Determine which rate parameters are fixed or free."""
        k = self.nstates
        free_positions: List[Tuple[int, int]] = []
        fixed_values: Dict[Tuple[int, int], float] = {}

        if self.model == "ER":
            fixed_vals = self.fixed_rates[~np.eye(k, dtype=bool)]
            fixed_vals = fixed_vals[~np.isnan(fixed_vals)]
            if fixed_vals.size > 0:
                if not np.allclose(fixed_vals, fixed_vals[0]):
                    raise ToytreeError("ER model requires a single shared rate")
                return {"mode": "er-fixed", "value": float(fixed_vals[0])}
            return {"mode": "er-free"}

        if self.model == "SYM":
            for i in range(k):
                for j in range(i + 1, k):
                    if np.isnan(self.fixed_rates[i, j]):
                        free_positions.append((i, j))
                    else:
                        fixed_values[(i, j)] = self.fixed_rates[i, j]
            return {"mode": "sym", "free": free_positions, "fixed": fixed_values}

        for i in range(k):
            for j in range(k):
                if i == j:
                    continue
                if np.isnan(self.fixed_rates[i, j]):
                    free_positions.append((i, j))
                else:
                    fixed_values[(i, j)] = self.fixed_rates[i, j]
        return {"mode": "ard", "free": free_positions, "fixed": fixed_values}

    def _params_to_rates(self, params: np.ndarray) -> np.ndarray:
        """Construct relative rates from the parameter vector."""
        k = self.nstates
        rates = np.zeros((k, k))
        info = self._rate_param_info

        if info["mode"] == "er-fixed":
            rates[:] = info["value"]
            np.fill_diagonal(rates, 0.0)
            return rates

        if info["mode"] == "er-free":
            rate = float(np.exp(params[0]))
            rates[:] = rate
            np.fill_diagonal(rates, 0.0)
            return rates

        if info["mode"] == "sym":
            for idx, (i, j) in enumerate(info["free"]):
                rates[i, j] = np.exp(params[idx])
                rates[j, i] = rates[i, j]
            for (i, j), value in info["fixed"].items():
                rates[i, j] = value
                rates[j, i] = value
            np.fill_diagonal(rates, 0.0)
            return rates

        # ARD
        for idx, (i, j) in enumerate(info["free"]):
            rates[i, j] = np.exp(params[idx])
        for (i, j), value in info["fixed"].items():
            rates[i, j] = value
        np.fill_diagonal(rates, 0.0)
        return rates

    def _parameter_count(self) -> int:
        """Return number of free parameters in the model."""
        rate_info = self._rate_param_info

        if rate_info["mode"] == "er-fixed":
            return 0
        if rate_info["mode"] == "er-free":
            return 1
        return len(rate_info["free"])

    def _build_qmatrix(
        self, params: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], np.ndarray]:
        """Construct Q, rates, stationary frequencies, and root prior."""
        rates = self._params_to_rates(params)
        model = MarkovModel(
            nstates=self.nstates,
            mtype=self.model,
            relative_rates=rates,
            root_prior=self.root_prior,
            rate_scalar=self.rate_scalar,
        )
        return model.qmatrix, rates, model.state_frequencies, model.root_prior

    def _log_messages(self, qmatrix):
        """Return log subtree likelihoods, child messages and transitions."""
        likelihoods, messages, transitions = {}, {}, {}
        # Branches with identical durations share their transition matrix.
        by_length = {}
        for node in self.tree.traverse("postorder"):
            loglik = self._observation_log_mask(node)
            for child in node.children:
                length = float(child.dist)
                if length not in by_length:
                    prob = expm(qmatrix * length)
                    if not np.isfinite(prob).all() or np.min(prob) < -1e-12:
                        raise ToytreeError("Invalid CTMC transition probabilities.")
                    # Remove only signed roundoff, preserving exact impossible
                    # transitions as -inf instead of assigning positive mass.
                    with np.errstate(divide="ignore"):
                        by_length[length] = np.log(np.maximum(prob, 0.0))
                transitions[child] = by_length[length]
                messages[child] = logsumexp(
                    transitions[child] + likelihoods[child][None, :], axis=1
                )
                loglik = loglik + messages[child]
            likelihoods[node] = loglik
        return likelihoods, messages, transitions

    def _observation_log_mask(self, node):
        """Return log emission constraints, including observed internal nodes."""
        mask = np.zeros(self.nstates)
        state = self.tip_states[node.idx]
        if not np.isnan(state):
            mask[:] = -np.inf
            mask[int(state)] = 0.0
        return mask

    def _compute_conditional_likelihoods(self, qmatrix):
        """Return scaled subtree likelihoods for conditional stochastic mapping.

        Each node vector has maximum one; node-specific scales cancel in
        conditional sampling. Fitting uses the original log messages instead.
        """
        likelihoods, _, _ = self._log_messages(qmatrix)
        return {
            node: np.exp(values - np.max(values))
            if np.isfinite(values).any()
            else np.zeros(self.nstates)
            for node, values in likelihoods.items()
        }

    def _pruning_log_likelihood(self, qmatrix, root_prior):
        """Return log likelihood, with -inf for impossible observations."""
        likelihoods, _, _ = self._log_messages(qmatrix)
        with np.errstate(divide="ignore"):
            return float(
                logsumexp(likelihoods[self.tree.treenode] + np.log(root_prior))
            )

    def _pruning_likelihood(self, qmatrix, root_prior):
        """Return likelihood on its original scale (may underflow to zero)."""
        return float(np.exp(self._pruning_log_likelihood(qmatrix, root_prior)))

    def _compute_node_posteriors(self, qmatrix, root_prior):
        """Return conditional posteriors using log-domain inside/outside passes."""
        likelihoods, messages, transitions = self._log_messages(qmatrix)
        with np.errstate(divide="ignore"):
            up = {self.tree.treenode: np.log(root_prior)}
        posterior = np.zeros((self.tree.nnodes, self.nstates))
        for node in self.tree.traverse("preorder"):
            joint = up[node] + likelihoods[node]
            norm = logsumexp(joint)
            if not np.isfinite(norm):
                raise ToytreeError(
                    "Ancestral-state inference produced zero or invalid posterior mass "
                    f"at node {node.idx}. Check observations, fixed_rates and root_prior."
                )
            posterior[node.idx] = np.exp(joint - norm)
            # Prefix/suffix sums avoid both O(degree**2) work and -inf subtraction.
            children = node.children
            suffix = [np.zeros(self.nstates) for _ in range(len(children) + 1)]
            for i in range(len(children) - 1, -1, -1):
                suffix[i] = suffix[i + 1] + messages[children[i]]
            prefix = up[node] + self._observation_log_mask(node)
            for i, child in enumerate(children):
                parent_weight = prefix + suffix[i + 1]
                up[child] = logsumexp(
                    parent_weight[:, None] + transitions[child], axis=0
                )
                prefix = prefix + messages[child]
        prob_df = pd.DataFrame(
            posterior, index=range(self.tree.nnodes), columns=self.state_names
        )
        state_df = pd.DataFrame(
            np.array(self.state_names, dtype=object)[posterior.argmax(axis=1)],
            index=range(self.tree.nnodes),
            columns=["state"],
        )
        return prob_df, state_df

    def _neg_log_likelihood(self, params):
        """Negative log likelihood without probability-floor clipping."""
        qmatrix, _, _, root_prior = self._build_qmatrix(params)
        return -self._pruning_log_likelihood(qmatrix, root_prior)

    def fit(self, compute_posteriors: bool = False) -> PCMDiscreteCTMCFitResult:
        """Fit the model parameters with ML and return a result object.

        Parameters
        ----------
        compute_posteriors: bool
            If True, compute node posterior probabilities and inferred
            states during fitting. This is not required for fitting the
            model parameters alone.
        """
        nparams = self._parameter_count()
        if nparams == 0:
            params = np.empty(0)
            qmatrix, rates, freqs, root_prior = self._build_qmatrix(params)
            log_likelihood = -self._neg_log_likelihood(params)
            return PCMDiscreteCTMCFitResult(
                nstates=self.nstates,
                model=self.model,
                relative_rates=rates,
                state_frequencies=freqs,
                root_prior=root_prior,
                state_labels=tuple(self.state_names),
                qmatrix=qmatrix,
                log_likelihood=log_likelihood,
                fixed_rates=self.fixed_rates,
                nparams=0,
                converged=bool(np.isfinite(log_likelihood)),
                optimizer_message="fixed rates"
                if np.isfinite(log_likelihood)
                else "impossible observations",
                nobs=int(self.data.notna().sum()),
            )

        positive_edges = [node.dist for node in self.tree[:-1] if node.dist > 0]
        scale = 1.0 / np.mean(positive_edges) if positive_edges else 1.0
        center = float(np.log(scale))
        bounds = [(center - 20.0, center + 10.0)] * nparams
        starts = [np.full(nparams, center + offset) for offset in (-2.0, 0.0, 2.0)]
        results = [
            minimize(self._neg_log_likelihood, start, method="L-BFGS-B", bounds=bounds)
            for start in starts
        ]
        valid = [res for res in results if res.success and np.isfinite(res.fun)]
        result = min(
            valid or results,
            key=lambda res: res.fun if np.isfinite(res.fun) else np.inf,
        )
        qmatrix, rates, freqs, root_prior = self._build_qmatrix(result.x)

        return PCMDiscreteCTMCFitResult(
            nstates=self.nstates,
            model=self.model,
            relative_rates=rates,
            state_frequencies=freqs,
            root_prior=root_prior,
            state_labels=tuple(self.state_names),
            qmatrix=qmatrix,
            log_likelihood=-result.fun,
            fixed_rates=self.fixed_rates,
            nparams=nparams,
            converged=bool(result.success and np.isfinite(result.fun)),
            optimizer_message=str(result.message),
            optimizer_nit=int(result.nit),
            optimizer_nfev=sum(int(res.nfev) for res in results),
            boundary=bool(
                np.any(np.isclose(result.x, center - 20.0))
                or np.any(np.isclose(result.x, center + 10.0))
            ),
            nobs=int(self.data.notna().sum()),
        )


@add_subpackage_method(PhyloCompAPI)
def fit_discrete_ctmc(
    tree,
    data: Union[str, pd.Series],
    nstates: int,
    model: str,
    fixed_rates: Optional[np.ndarray] = None,
    root_prior: Optional[np.ndarray] = None,
    state_names: Optional[Sequence[Any]] = None,
) -> PCMDiscreteCTMCFitResult:
    """Fit an ER, SYM, or ARD continuous-time Markov model to one trait.

    Series align by exact node name/index; duplicate or overlapping identities
    are errors. Missing observations are marginalized, including missing tips.
    Entered internal states are fixed evidence. Branch durations must be finite
    and nonnegative; a zero branch is an identity transition. Off-diagonal Q
    entries are rates per branch-time unit, with no expected-rate normalization.
    Root priors remain separate from stationary frequencies. The result adds
    converged, optimizer_message, optimizer_nit, optimizer_nfev, boundary and
    nobs diagnostics; an impossible observation has log_likelihood=-inf and
    converged=False. Three deterministic starting rates are used. Free rates
    are searched in log space within [log(1/mean_positive_edge)-20,
    log(1/mean_positive_edge)+10]; boundary flags this numerical search limit.
    Fixed zero rates are exact. A single character often cannot identify high
    rates; convergence alone does not establish statistical precision.

    The likelihood is computed on the fixed input tree by Felsenstein pruning.
    Off-diagonal entries of Q are parameterized directly subject to the named
    model constraint; stationary frequencies are derived from Q and are not
    independently estimated.

    Parameters
    ----------
    tree : ToyTree
        Tree with finite nonnegative branch lengths. Rate estimates are in
        expected transitions per branch-length unit.
    data : str | pandas.Series
        Trait observations as a node-feature name or a Series indexed by node
        idx, unique node name, or tip name. Tip-only data are the normal use
        case. Missing values are permitted. Nonmissing internal observations
        are treated as hard constraints and trigger a warning.
    nstates : int
        Total number of modeled states, including any states absent from the
        observations. Must be at least two and no smaller than the number of
        observed labels.
    model : {"ER", "SYM", "ARD"}
        Rate constraint. ER estimates one shared off-diagonal rate, SYM one
        rate per unordered pair, and ARD one rate per ordered pair, except
        where ``fixed_rates`` fixes entries.
    fixed_rates : numpy.ndarray | None, default=None
        Optional ``(nstates, nstates)`` matrix in ``state_names`` order.
        Numeric off-diagonal entries are fixed and ``numpy.nan`` entries are
        estimated. Diagonals are ignored. ER/SYM fixed entries must obey their
        equality constraints.
    root_prior : numpy.ndarray | None, default=None
        Fixed root-state probability vector in ``state_names`` order. It enters
        the likelihood but is separate from Q. If None, the unique stationary
        distribution implied by each candidate Q is used.
    state_names : sequence[str] | sequence[int] | None, default=None
        Complete state labels in Q row/column order. A Series returned directly
        by ``simulate_discrete_trait`` supplies this order through metadata.
        Specify it explicitly after conversions that discard pandas metadata,
        especially for direction-sensitive ARD models.

    Returns
    -------
    PCMDiscreteCTMCFitResult
        Fitted Q, relative rates, root prior, derived stationary frequencies,
        state-label order, maximized log likelihood, and parameter count.

    Raises
    ------
    ToytreeError
        If tree, data, state labels, root prior, rate constraints, or model name
        are invalid, or a stationary root prior cannot be defined.

    Notes
    -----
    The internal model scale parameter is intentionally not exposed in this
    user-facing wrapper. For advanced fixed-rate workflows that require direct
    control over the CTMC scale, instantiate `DiscreteMarkovModelFit` directly.
    """
    fitter = DiscreteMarkovModelFit(
        tree=tree,
        data=data,
        nstates=nstates,
        model=model,
        fixed_rates=fixed_rates,
        root_prior=root_prior,
        state_names=state_names,
    )
    return fitter.fit(compute_posteriors=False)


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_ctmc(
    tree,
    data: Union[str, pd.Series],
    nstates: int,
    model: str,
    fixed_rates: Optional[np.ndarray] = None,
    root_prior: Optional[np.ndarray] = None,
    inplace: bool = False,
    state_names: Optional[Sequence[Any]] = None,
) -> Dict[str, object]:
    """Infer ancestral discrete trait states under a CTMC model.

    The CTMC, rate units and identity alignment are those of fit_discrete_ctmc.
    Missing observations are marginalized; internal observations constrain
    both downward and upward likelihood messages. Returned probability tuples
    follow model_fit.state_labels (Q order), not alphabetical display order.
    Probabilities condition on fitted rates and the supplied/resolved root
    prior, excluding parameter uncertainty. Impossible observations raise an
    actionable zero-posterior-mass error rather than being clipped positive.
    Inspect model_fit convergence and boundary diagnostics before interpretation.

    This function fits a discrete-state CTMC model and computes posterior
    state probabilities for all nodes on a tree. Observations can be provided
    for tip nodes only (typical empirical data) or for a mixture of tips and
    internal nodes. Any non-missing internal-node observations trigger a
    warning and are treated as hard constraints during pruning (e.g., fossil
    assignments), which can affect both fitted parameters and ancestral
    reconstructions.

    Parameters
    ----------
    tree : ToyTree
        Tree on which to fit the model and infer ancestral states.
    data : str | pd.Series
        Trait observations as either a node feature name on ``tree`` or a
        pandas Series. The Series may contain values for all nodes or tips
        only. If only tips are provided, internal nodes are filled with NaN.
        Any non-missing values on internal nodes are treated as fixed
        constraints and therefore are not inferred. Observed states must be
        all ``int`` or all ``str`` (booleans are not allowed and mixed types
        are rejected).
    nstates : int
        Total number of states in the CTMC model (including potentially
        unobserved states).
    model : str
        Rate model parameterization. Supported values are ``"ER"``, ``"SYM"``,
        and ``"ARD"``.
    fixed_rates : np.ndarray | None
        Optional ``(nstates, nstates)`` relative-rate matrix with numeric
        values for fixed entries and ``np.nan`` for free entries. Diagonal
        entries are ignored and set to zero. For ``ER`` and ``SYM`` models,
        mirrored off-diagonal entries must be specified symmetrically.
    root_prior : np.ndarray | None
        Optional root-state prior probability vector of length ``nstates``.
        This is not a separate parameter of Q and does not directly set its
        stationary frequencies. It does enter the likelihood and can therefore
        affect fitted rate estimates. If None, Q's unique stationary
        distribution is used.
    state_names : sequence[str] | sequence[int] | None
        Complete state labels in Q-matrix row/column order. When ``data`` is a
        Series returned directly by ``simulate_discrete_trait``, its stored
        state order is used automatically. Supply this explicitly if the data
        have passed through a format that discards pandas metadata.
    inplace : bool
        If True, write inferred states and posterior tuples to the input tree
        as node features. If False, the input tree is not modified.

    Returns
    -------
    dict[str, object]
        Dictionary with keys:

        - ``"model_fit"``: fitted ``PCMDiscreteCTMCFitResult``.
        - ``"data"``: ``pd.DataFrame`` indexed by numeric node idx labels.

        The dataframe contains:

        - ``"{trait}_anc"``: maximum-posterior inferred state label per node.
        - ``"{trait}_anc_posterior"``: posterior probabilities per node as a
          tuple ordered by the fitted model state labels.

    Raises
    ------
    ToytreeError
        If ``data`` is not a feature name or pandas Series, if trait states are
        not all discrete ``int`` or ``str`` values, if state types are mixed,
        if model-fitting inputs are invalid, or if the fitted CTMC constraints
        yield zero posterior mass for one or more nodes during ancestral-state
        reconstruction.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(8, seed=123)
    >>> data = toytree.pcm.simulate_discrete_trait(
    ...     tree=tree, nstates=3, model="ER", tips_only=True, seed=123
    ... )
    >>> tree = tree.set_node_data("X", dict(data), default=np.nan, inplace=False)
    >>> out = tree.pcm.infer_ancestral_states_discrete_ctmc(
    ...     "X", nstates=3, model="ARD"
    ... )
    >>> out["data"].head()
    """

    def _coerce_series_to_all_nodes(series: pd.Series) -> pd.Series:
        return align_series(tree, series)

    trait_name = None
    if isinstance(data, str):
        trait_name = data
        series = tree.get_node_data(data, missing=float("nan"))
        data = _coerce_series_to_all_nodes(series)
    elif isinstance(data, pd.Series):
        trait_name = data.name
        data = _coerce_series_to_all_nodes(data)
    else:
        raise ToytreeError("data must be a feature name (str) or pandas Series")
    if not trait_name:
        trait_name = "trait"

    # Internal node observations are valid, but they constrain the pruning
    # recursion instead of being reconstructed. Warn once so users do not
    # mistake pre-filled ancestral states for inferred results.
    ninternal = int(pd.Series(data.iloc[tree.ntips :]).notna().sum())
    if ninternal:
        print(
            "warning: infer_ancestral_states_discrete_ctmc() received "
            f"{ninternal} non-missing internal node state(s); these are "
            "treated as fixed constraints and will not be inferred.",
            file=sys.stderr,
        )

    observed = pd.Series(data).dropna().unique().tolist()
    if observed:
        valid_types = (int, np.integer, str)
        if not all(
            isinstance(v, valid_types) and not isinstance(v, bool) for v in observed
        ):
            raise ToytreeError("trait states must be int or str")
        types = {type(v) for v in observed}
        if len(types) > 1:
            raise ToytreeError("trait states must be all int or all str (no mixing)")

    fitter = DiscreteMarkovModelFit(
        tree=tree,
        data=data,
        nstates=nstates,
        model=model,
        fixed_rates=fixed_rates,
        root_prior=root_prior,
        state_names=state_names,
    )
    result = fitter.fit(compute_posteriors=False)
    node_probs, node_states = fitter._compute_node_posteriors(
        result.qmatrix, result.root_prior
    )
    probs_by_node = node_probs.to_numpy()
    if inplace:
        prob_mapping = {i: tuple(probs_by_node[i]) for i in range(tree.nnodes)}
        state_mapping = node_states["state"].to_dict()
        tree.set_node_data(
            feature=f"{trait_name}_anc_posterior",
            data=prob_mapping,
            inplace=True,
        )
        tree.set_node_data(
            feature=f"{trait_name}_anc",
            data=state_mapping,
            inplace=True,
        )

    df = pd.DataFrame(index=range(tree.nnodes))
    df[f"{trait_name}_anc"] = node_states["state"]
    df[f"{trait_name}_anc_posterior"] = [tuple(row) for row in node_probs.to_numpy()]
    return {
        "model_fit": result,
        "data": df,
    }
