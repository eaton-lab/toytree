#!/usr/bin/env python

"""Simulate finite-state traits under continuous-time Markov chains.

The public API constructs direct-Q equal-rates (ER), symmetric-rates (SYM),
and all-rates-different (ARD) models and simulates states from the root toward
the tips. Root probabilities are kept separate from the transition-rate
parameterization.
"""

from __future__ import annotations

import string
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Optional, Sequence

import numpy as np
import pandas as pd
import scipy.linalg

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared.validation import (
    RNGSeed,
    get_rng,
    make_node_series,
    validate_bool,
    validate_feature_name,
    validate_positive_int,
    validate_state_labels,
    validate_tree,
)
from toytree.pcm.src.discrete.markov_model import MarkovModel
from toytree.utils.src.exceptions import ToytreeError

if TYPE_CHECKING:
    from toytree.core import ToyTree

__all__ = [
    "simulate_discrete_trait",
]


@dataclass
class DiscreteMarkovSimulator:
    """Simulate a discrete trait on a tree given a Q-matrix.

    This is intended primarily for internal use by toytree.pcm,
    with the user-facing functions available from factory functions
    like :meth:`simulate_discrete_trait`. This takes as input a
    ToyTree and MarkovModel instances
    """

    tree: ToyTree
    """: Tree with edge durations in units reciprocal to model rates."""
    model: MarkovModel
    """: MarkovModel object with parameterized Q matrix."""
    seed: RNGSeed = None
    """: Seed or caller-supplied random stream, consumed in place."""
    rng: np.random.Generator = field(init=False)
    """: Validated generator owned by this simulation execution."""

    def __post_init__(self):
        self.tree = validate_tree(self.tree)
        self.rng = get_rng(self.seed)

    def _edge_sim(self, state: int, time: float) -> int:
        """Return the state at end of this time given starting state."""
        prob = scipy.linalg.expm(self.model.qmatrix * time)
        return int(self.rng.choice(self.model.nstates, p=prob[state]))

    def _traversal_sim(self) -> np.ndarray:
        """Traverse tree from root to tips simulating trait."""
        arr = np.zeros(self.tree.nnodes, dtype=np.int64)

        # MarkovModel resolves a missing root prior to the stationary
        # distribution during construction.
        arr[-1] = self.rng.choice(self.model.nstates, p=self.model.root_prior)

        # traverse down tree simulating traits
        for node in self.tree[::-1][1:]:
            parent_state = arr[node.up._idx]
            state = self._edge_sim(parent_state, node._dist)
            arr[node._idx] = state
        return arr

    def run(self) -> np.ndarray:
        """Return one simulated realization indexed by node idx."""
        return self._traversal_sim()


def _default_state_labels(nstates: int) -> list[str]:
    """Return default state labels for a discrete simulation."""
    if nstates <= len(string.ascii_uppercase):
        return list(string.ascii_uppercase[:nstates])
    return [str(i) for i in range(nstates)]


def _coerce_state_labels(
    state_labels: Sequence[Any] | None,
    nstates: int,
) -> list[Any]:
    """Return validated state labels for a discrete simulation."""
    if state_labels is None:
        return _default_state_labels(nstates)
    return validate_state_labels(state_labels, nstates)


####################################################################
# API Exposed functions
####################################################################


@add_subpackage_method(PhyloCompAPI)
def simulate_discrete_trait(
    tree: ToyTree,
    nstates: int,
    model: str = "ER",
    relative_rates: float | np.ndarray | None = None,
    root_prior: Optional[np.ndarray] = None,
    rate_scalar: float = 1.0,
    tips_only: bool = False,
    name: str = "X",
    state_labels: Sequence[Any] | None = None,
    seed: RNGSeed = None,
    inplace: bool = False,
) -> pd.Series:
    """Return trait values simulated under a discrete Markov model.

    State histories are generated from the root toward the tips using
    ``P(t) = expm(Q*t)`` on each edge. Parameters may be supplied explicitly;
    otherwise ER uses unit relative rates and SYM/ARD sample valid relative
    rates from the same random stream used for state evolution.

    Parameters
    ----------
    tree : toytree.ToyTree
        Tree on which to simulate. It need not be ultrametric. Edge lengths
        must be finite and nonnegative and must use units reciprocal to the
        transition-rate units.
    nstates : int
        The number of states to simulate. By default, states are labeled
        ``"A"``, ``"B"``, ``"C"``, ... for small state spaces and fall back
        to numeric strings for larger ``nstates``.
    model : {"ER", "SYM", "ARD"}, default="ER"
        Constraint on the off-diagonal rates; names are case-insensitive.
        ER shares one rate, SYM shares a rate for each unordered state pair,
        and ARD permits every directional rate to differ.
    relative_rates : numpy.ndarray | None, default=None
        Finite nonnegative ``(nstates, nstates)`` matrix in ``state_labels``
        order. Diagonal values are ignored. A scalar/one-element value is
        accepted for ER. If None, ER uses ones and SYM/ARD sample valid rates.
    root_prior : numpy.ndarray | None, default=None
        Root-state probabilities in ``state_labels`` order. The supplied prior
        affects only root sampling, not Q or its stationary frequencies. If
        None, the root is sampled from Q's unique stationary distribution.
        Reducible ER/SYM models instead use a canonical uniform prior, whereas
        reducible ARD requires this argument. A one-hot vector fixes the root.
    rate_scalar : float, default=1.0
        Finite nonnegative multiplier in transitions per branch-length unit.
        For example, if tree edges are in years, ``1e-6`` means that a unit
        relative rate corresponds to one expected transition per million
        years. Zero produces no transitions.
    tips_only : bool, default=False
        If True values are only returned for tip Nodes, else values are
        returned for all Nodes in the tree.
    name : str, default="X"
        Name for the returned Series and for inplace storage on the tree when
        ``inplace=True``.
    state_labels : Sequence[str] | Sequence[int] | None, default=None
        Labels to substitute for simulated integer state indices in the
        entered order. If None, defaults are uppercase single-letter labels
        for ``nstates <= 26`` and numeric strings otherwise.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Random-number source. A supplied Generator is consumed in place;
        sampled model parameters and trait evolution use one continuous random
        stream. Integer and SeedSequence inputs initialize a new Generator.
    inplace : bool, default=False
        If True, simulated trait data are also written to the input tree as
        node features. The simulated Series is still returned.

    Returns
    -------
    pandas.Series
        Simulated trait values indexed by numeric node idx, or tip idx only if
        ``tips_only=True``. Metadata on the Series records the state order, Q,
        and root prior so direct input to ``fit_discrete_ctmc`` preserves ARD
        directionality.

    Raises
    ------
    ToytreeError
        If the tree or any model/output/random-number parameter is invalid.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(10)
    >>> x = toytree.pcm.simulate_discrete_trait(tree, 3, "ER")
    >>> x.name
    'X'
    >>> y = toytree.pcm.simulate_discrete_trait(
    ...     tree=tree,
    ...     nstates=3,
    ...     model="SYM",
    ...     name="ecotype",
    ...     state_labels=["A", "B", "C"],
    ...     tips_only=True,
    ... )
    """
    tree = validate_tree(tree)
    nstates = validate_positive_int(nstates, "nstates")
    if nstates < 2:
        raise ToytreeError("nstates must be at least 2.")
    tips_only = validate_bool(tips_only, "tips_only")
    inplace = validate_bool(inplace, "inplace")
    name = validate_feature_name(name)
    labels = _coerce_state_labels(state_labels, nstates)
    rng = get_rng(seed)
    model = MarkovModel(
        mtype=str(model).upper(),
        nstates=nstates,
        relative_rates=relative_rates,
        root_prior=root_prior,
        rate_scalar=rate_scalar,
        seed=rng,
    )
    simulator = DiscreteMarkovSimulator(
        tree=tree,
        model=model,
        seed=rng,
    )
    indices = simulator.run()
    values = np.asarray(labels, dtype=object)[indices]
    traits = make_node_series(
        tree,
        values,
        name=name,
        tips_only=tips_only,
        inplace=False,
        dtype=object,
    )
    # Preserve the complete state-space order even when a realized sample does
    # not contain every state. ``fit_discrete_ctmc`` reads this metadata from a
    # directly supplied Series; ``state_labels=`` remains available after data
    # have been copied through formats that do not retain pandas attrs.
    traits.attrs["metadata"] = {"state_labels": tuple(labels)}
    traits.attrs["state_labels"] = tuple(labels)
    traits.attrs["model"] = model.mtype.value
    traits.attrs["qmatrix"] = tuple(tuple(row) for row in model.qmatrix)
    traits.attrs["root_prior"] = tuple(model.root_prior)
    if inplace:
        tree.set_node_data(name, traits, default=np.nan, inplace=True)
    return traits
