"""Posterior result presentation, independent of threshold chain execution."""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.utils import ToytreeError

from ._threshold_model import PRIOR_VERSION


@dataclass(repr=False)
class PCMDiscreteThresholdMCMCFitResult:
    """Posterior samples and sampling diagnostics for one ordered BM or OU trait.

    This is a posterior result, without an observed log likelihood, AIC, or
    ML standard errors. ``model`` is ``threshold-BM`` or ``threshold-OU``;
    diffusion is fixed to one squared liability unit per branch-time unit.
    ``state_labels`` gives
    category order; ``priors`` and ``prior_version`` record the exact proper
    priors. ``thresholds_input=None`` identifies estimated positive gaps for
    more than two categories. The first cut is always zero.

    ``group_liability_draws`` has shape (chains, retained draws, unique liability
    groups), contracting exactly zero-length edges. ``node_groups`` maps every
    node index to its group. ``liability_draws`` expands these to node order on
    access; ``threshold_draws`` has shape (chains, retained draws, nstates-1).
    ``storage_path`` identifies persistent storage, or None for memory results.
    Persistent arrays are read-only memory maps whose directory must remain
    available. ``execution_provenance`` records the sampler and numerical
    environment. ``get_liability_draws(nodes)`` selects integer node indices;
    unlike ``liability_draws``, it allocates only the requested nodes.
    Arrays retain chain identity and order; never concatenate chains before
    calculating sampling diagnostics. Numerical failures leave NaNs after each
    chain's last retained draw, with an error in ``chain_diagnostics``.

    ``complete`` requires every requested sweep of every chain to finish.
    ``converged`` additionally requires rank-normalized split/folded R-hat <=
    1.01 and bulk/tail ESS >= 400 for every nonfixed unique liability, cut and
    log gap. This operational check does not prove convergence or model fit.
    Fixed quantities have zero MCSE and undefined R-hat/ESS. An unmoving sampled
    quantity has undefined diagnostics and fails the check. ``summary`` reports
    mean, sample SD, median, equal-tail 95% credible interval and diagnostics;
    incomplete results deliberately have no pooled posterior summaries.
    ``parameter_summary`` selects root/cuts/log gaps and OU process parameters;
    ``liability_summary``
    expands group summaries to integer node indices. MCSE is uncertainty in
    the estimated posterior mean, distinct from the posterior SD.

    ``run_history`` records diagnostic checkpoints for optional bounded runs;
    it is empty for ordinary fixed-length calls. ``stopping_reason`` is None
    for those calls, otherwise diagnostics_passed, max_steps_reached, or
    sampling_failed. For OU, ``chain_diagnostics`` also records alpha proposal,
    acceptance, invalid-proposal and tuning-step counts, plus
    ``alpha_proposal_sd``: the final proposal SD in log-alpha coordinates.
    Counters include burnin; tuning freezes before retained sampling. A fixed
    alpha has no proposals. OU blocked runs also report optimum_joint_updates,
    root_joint_updates and shared_joint_updates (exact conditional draws), plus
    joint_roundoff_corrections (scalar inward rounding steps). Their additional
    alpha_joint_proposals, alpha_joint_accepts, alpha_joint_invalid_proposals,
    alpha_joint_support_rejections and alpha_joint_tuning_steps describe the
    innovation-coordinate alpha move; alpha_joint_proposal_sd is its final
    log-alpha proposal SD. These counts include burnin. R-hat/ESS assess the
    retained chains.

    ``probability_diagnostics`` is populated when an ancestral
    probability precision target is requested; its index is (group, state),
    with original nodes mapped through ``node_groups``. ``converged`` retains
    the coordinate-based rule above, so a bounded run can reach its budget
    with converged=True while probability checks remain unsatisfied.

    OU ``alpha_draws`` has shape (chains, draws); ``optimum_draws`` has shape
    (chains, draws, regimes), ordered by ``regime_labels``. Both are views of
    ``process_draws`` and are None for BM. Alpha is in inverse branch-time units;
    optima are in identified liability units. ``regime_codes`` gives each node's
    incoming-edge regime index (the root code specifies a tied root optimum).
    ``alpha_input`` and ``optimum_input`` record fixed values or None for estimated
    parameters. ``time_scale`` is maximum root-to-tip duration. ``identifiability``
    records a conditional mean-design check, separate from sampling convergence.
    A full-rank design does not guarantee identification from categories.

    ``root_model`` records prior, fixed or optimum conditioning. A root tied to
    an estimated optimum retains that optimum's posterior uncertainty. OU
    ``converged`` also requires alpha, log-alpha and all estimated optima to pass.
    Half-life intervals should be computed from log(2)/alpha_draws, not by
    transforming a mean alpha. Parameter draws must remain paired with liabilities
    and cuts when predicting or reconstructing.

    Sampling integrates estimated root, threshold and OU parameter uncertainty
    under the stated priors, conditional on the supplied tree, fixed diffusion,
    supplied regimes and any fixed parameter values. It does not include tree
    uncertainty, observation
    misclassification, or uncertainty in parameters fixed by the caller.
    """

    state_labels: tuple
    trait_name: str
    nobs: int
    nobserved_groups: int
    root_state: object
    thresholds_input: object
    priors: dict
    group_liability_draws: np.ndarray = field(repr=False)
    threshold_draws: np.ndarray = field(repr=False)
    node_groups: np.ndarray = field(repr=False)
    root_group: int
    sample_steps: np.ndarray
    chain_seeds: tuple
    sampler_settings: dict
    chain_diagnostics: pd.DataFrame
    summary: pd.DataFrame
    complete: bool
    converged: bool
    sampler_message: str
    data_fingerprint: str = field(repr=False)
    storage_path: str | None = None
    execution_provenance: dict = field(default_factory=dict)
    run_history: pd.DataFrame = field(default_factory=pd.DataFrame, repr=False)
    stopping_reason: str | None = None
    probability_diagnostics: pd.DataFrame | None = field(default=None, repr=False)
    process_draws: np.ndarray | None = field(default=None, repr=False)
    root_model: str | None = None
    regime_labels: tuple = ()
    regime_codes: np.ndarray | None = field(default=None, repr=False)
    regime_supplied: bool = False
    alpha_input: float | None = None
    optimum_input: tuple = ()
    time_scale: float | None = None
    identifiability: dict = field(default_factory=dict, repr=False)
    model: str = field(default="threshold-BM", init=False)
    prior_version: str = field(default=PRIOR_VERSION, init=False)

    @property
    def alpha_draws(self):
        """OU alpha samples (chain, draw), in inverse branch-time units; None for BM."""
        return None if self.process_draws is None else self.process_draws[:, :, 0]

    @property
    def optimum_draws(self):
        """OU optima (chain, draw, regime), ordered by regime_labels; None for BM."""
        return None if self.process_draws is None else self.process_draws[:, :, 1:]

    @property
    def liability_draws(self):
        """Return posterior liabilities in full node order (chains, draws, nodes)."""
        return self.group_liability_draws[:, :, self.node_groups]

    def get_liability_draws(self, nodes):
        """Return draws for a sequence of integer node indices, in supplied order.

        The returned array has shape (chains, retained draws, selected nodes).
        Selection allocates only the requested nodes and preserves duplicates.
        Indices must be nonnegative and smaller than the original node count.
        Persistent storage must remain available while reading a mapped result.
        """
        from numbers import Integral

        raw = np.asarray(nodes, dtype=object)
        if raw.ndim != 1 or any(
            isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral)
            for value in raw
        ):
            raise ToytreeError(
                "nodes must be a sequence of valid integer node indices."
            )
        indices = np.asarray(nodes)
        if (
            indices.ndim != 1
            or (indices.size and indices.dtype.kind not in "iu")
            or np.any(indices < 0)
            or np.any(indices >= len(self.node_groups))
        ):
            raise ToytreeError(
                "nodes must be a sequence of valid integer node indices."
            )
        from toytree.pcm.src.threshold._threshold_execution import read_draw_columns

        return read_draw_columns(
            self.group_liability_draws, self.node_groups[indices.astype(int)]
        )

    @property
    def root_draws(self):
        """Return root liability draws, retaining chain and iteration axes."""
        return self.group_liability_draws[:, :, self.root_group]

    @property
    def diagnostics(self):
        """Return sampling checks for each unique liability, cut and log gap."""
        return self.summary.loc[
            :,
            [
                "rhat",
                "ess_bulk",
                "ess_tail",
                "ess_mean",
                "mcse_mean",
                "fixed",
                "status",
            ],
        ].copy()

    @property
    def parameter_summary(self):
        """Return root, cut and log-gap posterior summaries in their stated units."""
        return self.summary.loc[~self.summary.index.str.startswith("liability[")].copy()

    @property
    def liability_summary(self):
        """Return posterior liability summaries for all original node indices."""
        names = [
            "root_liability" if group == self.root_group else f"liability[{group}]"
            for group in self.node_groups
        ]
        result = self.summary.loc[names].copy()
        result.index = pd.RangeIndex(len(names), name="node")
        return result

    def __repr__(self):
        """Show chain completion and mixing without suggesting an ML objective."""
        return (
            f"PCMDiscreteThresholdMCMCFitResult(model={self.model!r}, "
            f"nstates={len(self.state_labels)}, "
            f"nobs={self.nobs}, complete={self.complete}, "
            f"converged={self.converged}"
            + (
                f", stopping_reason={self.stopping_reason!r}"
                if self.stopping_reason
                else ""
            )
            + ")"
        )
