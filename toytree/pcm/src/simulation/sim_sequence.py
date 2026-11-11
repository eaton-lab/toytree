"""Batched nucleotide simulation using the shared sequence likelihood models."""

from __future__ import annotations

from typing import Literal, overload

import numpy as np
import pandas as pd

from toytree.core.alignment import Alignment
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.core.tree import ToyTree
from toytree.infer.src.likelihood.sequence_tree import _validate_tree_model
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import SiteRateMixture, _validate_mixture
from toytree.utils import ToytreeError

__all__ = ["simulate_sequence_alignment"]


@overload
def simulate_sequence_alignment(
    tree: ToyTree,
    nsites: int = 1000,
    *,
    model: NucleotideModel | None = None,
    rate_mixture: SiteRateMixture | None = None,
    seed: int | None = None,
    full: Literal[False] = False,
    return_type: Literal["alignment"] = "alignment",
) -> Alignment: ...


@overload
def simulate_sequence_alignment(
    tree: ToyTree,
    nsites: int = 1000,
    *,
    model: NucleotideModel | None = None,
    rate_mixture: SiteRateMixture | None = None,
    seed: int | None = None,
    full: Literal[False] = False,
    return_type: Literal["dict"],
) -> dict[str, str]: ...


@overload
def simulate_sequence_alignment(
    tree: ToyTree,
    nsites: int = 1000,
    *,
    model: NucleotideModel | None = None,
    rate_mixture: SiteRateMixture | None = None,
    seed: int | None = None,
    full: Literal[True],
    return_type: Literal["alignment", "dict"] = "alignment",
) -> dict[str, object]: ...


@overload
def simulate_sequence_alignment(
    tree: ToyTree,
    nsites: int = 1000,
    *,
    model: NucleotideModel | None = None,
    rate_mixture: SiteRateMixture | None = None,
    seed: int | None = None,
    full: bool = False,
    return_type: Literal["alignment", "dict"] = "alignment",
) -> Alignment | dict[str, str] | dict[str, object]: ...


@add_subpackage_method(PhyloCompAPI)
def simulate_sequence_alignment(
    tree: ToyTree,
    nsites: int = 1000,
    *,
    model: NucleotideModel | None = None,
    rate_mixture: SiteRateMixture | None = None,
    seed: int | None = None,
    full: bool = False,
    return_type: Literal["alignment", "dict"] = "alignment",
) -> Alignment | dict[str, str] | dict[str, object]:
    """Simulate aligned DNA on a fixed tree without modifying the tree.

    Sites evolve independently under a nucleotide substitution model. The
    resulting sequences are homologous by construction; no indels are simulated.

    Parameters
    ----------
    tree : ToyTree
        Tree with unique, nonempty tip names and finite, nonnegative branch
        lengths. Lengths measure expected substitutions per site at stationarity,
        averaged over site-rate categories. The root stem is ignored, and the
        root sequence is sampled from the model's stationary base frequencies.
    nsites : int, default=1000
        Positive number of alignment columns to simulate.
    model : NucleotideModel or None, default=None
        Fixed substitution model. None selects JC69 with equal base frequencies
        and substitution rates. Model parameters are generating assumptions,
        not estimates fitted to the simulated sequences.
    rate_mixture : SiteRateMixture or None, default=None
        Fixed relative rates and category probabilities, normalized to weighted
        mean one. Each site independently draws one category that applies across
        all branches. None uses rate one. Zero-rate sites never change.
    seed : int or None, default=None
        Nonnegative seed for a local NumPy generator. Reproducibility requires
        the same tree traversal order, lengths, model, rate mixture, and seed.
        Selecting a different return format does not change the simulated bases.
    full : bool, default=False
        Return a report containing tip sequences, simulated ancestral sequences,
        and generating metadata instead of just the tip alignment.
    return_type : {"alignment", "dict"}, default="alignment"
        Tip-sequence representation, including the report's ``alignment`` field
        when full=True. "alignment" returns a compact immutable Alignment;
        "dict" returns tip names mapped to sequence strings in tree tip order.
        Dictionary-dependent callers can request "dict" or use ``.to_dict()``
        on the default Alignment result.

    Returns
    -------
    Alignment or dict
        With full=False, the selected tip-sequence representation. With
        full=True, a dictionary containing ``alignment``, ``ancestral_sequences``
        (DataFrame indexed by internal node index, with name and sequence),
        ``model`` (model name), ``base_frequencies``, ``nsites``,
        ``ignored_root_stem``, ``rate_mixture``, ``site_categories`` (zero-based
        category indices in original site order), and ``site_rates`` (relative
        rates in original site order). Ancestors and categories are simulated
        states, not reconstructed ancestors or inferred site assignments.

    Raises
    ------
    ToytreeError
        If the tree, model, rate mixture, site count, seed, flags, or return type
        is invalid, or a rate-scaled branch length exceeds numerical precision.

    Examples
    --------
    >>> import toytree
    >>> tree = toytree.tree("((a:0.1,b:0.1):0.1,c:0.2);")
    >>> alignment = tree.pcm.simulate_sequence_alignment(100, seed=123)
    >>> alignment.shape
    (3, 100)
    >>> sequences = tree.pcm.simulate_sequence_alignment(
    ...     100, seed=123, return_type="dict"
    ... )
    >>> sequences == alignment.to_dict()
    True
    >>> report = tree.pcm.simulate_sequence_alignment(100, seed=123, full=True)
    >>> report["alignment"].shape
    (3, 100)
    """
    if return_type not in ("dict", "alignment"):
        raise ToytreeError("return_type must be 'dict' or 'alignment'.")
    model = _validate_tree_model(tree, model)
    mixture = _validate_mixture(rate_mixture)
    if (
        isinstance(nsites, (bool, np.bool_))
        or not isinstance(nsites, (int, np.integer))
        or nsites < 1
    ):
        raise ToytreeError("nsites must be a positive integer.")
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    if seed is not None and (
        isinstance(seed, (bool, np.bool_))
        or not isinstance(seed, (int, np.integer))
        or seed < 0
    ):
        raise ToytreeError("seed must be a nonnegative integer or None.")
    rng = np.random.default_rng(seed)
    states = {}
    states[tree.treenode.idx] = rng.choice(4, size=int(nsites), p=model._pi)
    categories = (
        np.zeros(int(nsites), dtype=int)
        if len(mixture.rates) == 1
        else rng.choice(len(mixture.rates), size=int(nsites), p=mixture.weights)
    )
    for parent in tree.treenode.traverse("preorder"):
        for child in parent.children:
            if child.dist == 0:
                states[child.idx] = states[parent.idx].copy()
                continue
            if mixture.rates == (1.0,):
                cumulative = model.transition_matrix(child.dist).cumsum(axis=1)
                cumulative[:, -1] = 1.0
                draws = rng.random(int(nsites))
                states[child.idx] = (
                    draws[:, None] > cumulative[states[parent.idx]]
                ).sum(axis=1)
                continue
            draws = rng.random(int(nsites))
            states[child.idx] = np.empty(int(nsites), dtype=int)
            for category, rate in enumerate(mixture.rates):
                mask = categories == category
                if not mask.any():
                    continue
                scaled = child.dist * rate
                if not np.isfinite(scaled):
                    raise ToytreeError(
                        "Rate-scaled branch length exceeds numerical precision."
                    )
                cumulative = model.transition_matrix(scaled).cumsum(axis=1)
                cumulative[:, -1] = 1.0
                states[child.idx][mask] = (
                    draws[mask, None] > cumulative[states[parent.idx][mask]]
                ).sum(axis=1)
    bases = np.array(list("ACGT"))
    sequences = {idx: "".join(bases[state]) for idx, state in states.items()}
    alignment = {node.name: sequences[node.idx] for node in tree[: tree.ntips]}
    if return_type == "alignment":
        alignment = Alignment(alignment)
    if not full:
        return alignment
    ancestors = pd.DataFrame(
        [(n.idx, n.name, sequences[n.idx]) for n in tree[tree.ntips :]],
        columns=["node_idx", "name", "sequence"],
    ).set_index("node_idx")
    return dict(
        alignment=alignment,
        ancestral_sequences=ancestors,
        model=model.name,
        rate_mixture=mixture,
        site_categories=categories.copy(),
        site_rates=np.asarray(mixture.rates)[categories],
        base_frequencies=model.base_frequencies,
        nsites=int(nsites),
        ignored_root_stem=tree.treenode.dist,
    )
