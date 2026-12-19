"""Exact unordered parsimony and count-preserving trait permutation tests."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from numbers import Integral, Number, Rational
from typing import Any

import numpy as np
import pandas as pd

from toytree.core import Node, ToyTree
from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared.validation import RNGSeed, get_rng

__all__ = ["consistency_and_retention_indices"]
_MISSING = object()
_PARSIMONY_ROWS = ("fitch_parsimony_score", "CI", "RI", "RCI")
_MAX_BATCH = 64
_WORKSPACE_BYTES = 16 * 1024**2


def convert_trait_to_idx_dict(
    tree: ToyTree,
    trait: str | Mapping[Any, Any] | pd.Series,
) -> dict[int, Any]:
    """Align complete discrete tip states without modifying the inputs.

    Accept a stored feature name, mapping, or labeled Series. Keys identify
    exact unique tip names, non-Boolean integer indices, or member Nodes.
    Duplicate resolved identities, missing/nonfinite numeric values, and
    unhashable states raise ValueError. Tuples are atomic state labels.
    Unsupported input or selector types raise TypeError. Branch units are
    irrelevant: only topology is used. Return a dict in tip index order.
    """
    if not isinstance(tree, ToyTree):
        raise TypeError("tree must be a ToyTree instance.")
    tips = list(tree[: tree.ntips])
    if isinstance(trait, str):
        normalized = {n.idx: getattr(n, trait, _MISSING) for n in tips}
    else:
        if not isinstance(trait, (Mapping, pd.Series)):
            raise TypeError("trait must be a feature name, Mapping, or labeled Series.")
        if isinstance(trait, pd.Series) and trait.index.has_duplicates:
            raise ValueError("Duplicate trait labels are not allowed.")
        names = {}
        for node in tips:
            names.setdefault(node.name, []).append(node)
        members = {id(n): n for n in tree}
        normalized = {}
        for query, value in trait.items():
            if isinstance(query, (bool, np.bool_)):
                raise TypeError("Boolean tip indices are not allowed.")
            if isinstance(query, Node):
                if id(query) not in members:
                    raise ValueError(
                        "Trait Node selectors must belong to the supplied tree."
                    )
                node = query
            elif isinstance(query, Integral):
                if not 0 <= int(query) < tree.nnodes:
                    raise ValueError(f"Tip index {query} is outside this tree.")
                node = tree[int(query)]
            elif isinstance(query, str):
                matches = names.get(query, [])
                if len(matches) != 1:
                    raise ValueError(
                        f"Tip name {query!r} must identify exactly one tip; "
                        f"matched {len(matches)}."
                    )
                node = matches[0]
            else:
                raise TypeError(
                    "Tip selectors must be exact names, integer indices, "
                    "or member Nodes."
                )
            if not node.is_leaf():
                raise ValueError("Trait mappings must be defined on tips only.")
            if node.idx in normalized:
                raise ValueError(
                    f"Duplicate resolved trait identity for tip {node.idx}."
                )
            normalized[node.idx] = value
    missing = [n.idx for n in tips if normalized.get(n.idx, _MISSING) is _MISSING]
    if missing:
        raise ValueError(
            f"trait input is missing values for one or more tips: {missing[:5]}"
        )
    for idx, value in normalized.items():
        try:
            hash(value)
        except TypeError as exc:
            raise ValueError(f"Tip {idx} requires discrete, hashable states.") from exc
        missing_value = pd.isna(value)
        if isinstance(missing_value, (bool, np.bool_)) and missing_value:
            raise ValueError(f"trait value for tip {idx} is missing.")
        if isinstance(value, Number) and not isinstance(value, Rational):
            try:
                finite = bool(np.isfinite(value))
            except TypeError:
                # Decimal/Fraction and other numeric scalars may lack a ufunc.
                finite = (
                    bool(value.is_finite())
                    if hasattr(value, "is_finite")
                    else bool(np.isfinite(complex(value)))
                )
            if not finite:
                raise ValueError(f"trait value for tip {idx} must be finite.")
    return {n.idx: normalized[n.idx] for n in tips}


def _get_parsimony_step_bounds(trait):
    """Return bounds m=K-1 and g=n-max(state frequency)."""
    counts = Counter(trait.values())
    return len(counts) - 1, sum(counts.values()) - max(counts.values())


def _get_ci_ri_rci(score, min_changes, max_changes):
    """Return defined ratios and NaN where a denominator vanishes."""
    if not min_changes <= score <= max_changes:
        raise RuntimeError("Parsimony score violates its theoretical step bounds.")
    ci = min_changes / score if score else np.nan
    ri = (
        (max_changes - score) / (max_changes - min_changes)
        if max_changes > min_changes
        else np.nan
    )
    return float(ci), float(ri), float(ci * ri)


def _permutation_pvalues(observed, null):
    """Inclusive finite-permutation tails; undefined or unrequested tests are NaN."""
    if not null.size or not np.isfinite(observed) or not np.isfinite(null).all():
        return np.nan, np.nan
    return float((np.count_nonzero(null >= observed) + 1) / (null.size + 1)), float(
        (np.count_nonzero(null <= observed) + 1) / (null.size + 1)
    )


class _SankoffScorer:
    """Reusable topology and bounded workspace for exact equal-cost scoring."""

    def __init__(self, tree, nstates, batch_size=1):
        self.ntips = tree.ntips
        self.schedule = [
            (n.idx, tuple(c.idx for c in n.children)) for n in tree if n.children
        ]
        self.work = np.empty((tree.nnodes, batch_size, nstates), dtype=np.int32)
        self.leaves = np.arange(tree.ntips)[:, None]

    def score(self, assignments):
        """Score integer assignments; -1 allows every state (unknown tip)."""
        count = assignments.shape[0]
        work = self.work[:, :count]
        work[: self.ntips] = self.ntips + 1
        work[self.leaves, np.arange(count)[None, :], np.maximum(assignments.T, 0)] = 0
        work[: self.ntips][assignments.T == -1] = 0
        for parent, children in self.schedule:
            work[parent] = 0
            for child in children:
                costs = work[child]
                work[parent] += np.minimum(costs, costs.min(axis=1, keepdims=True) + 1)
        return work[-1].min(axis=1)


def _encode(trait):
    """Encode atomic labels directly into a one-dimensional integer array."""
    labels = {}
    return np.array(
        [labels.setdefault(x, len(labels)) for x in trait.values()], dtype=np.int32
    )


def fitch_parsimony_score(tree: ToyTree, trait: str | Mapping | pd.Series) -> int:
    """Return the minimum number of equal-cost unordered changes on a fixed tree.

    Complete traits align by identity as in consistency_and_retention_indices.
    Branch lengths and rooting do not affect the score. Multifurcations are
    hard polytomies. Exact Sankoff scoring agrees with Fitch on binary trees;
    the historical helper name is retained. No node features are written and
    no ancestral reconstruction or transition-rate estimate is returned.
    """
    trait = convert_trait_to_idx_dict(tree, trait)
    m, g = _get_parsimony_step_bounds(trait)
    if m == g:
        return m
    states = _encode(trait)
    return int(_SankoffScorer(tree, m + 1).score(states[None, :])[0])


@add_subpackage_method(PhyloCompAPI)
def consistency_and_retention_indices(
    tree: ToyTree,
    trait: str | Mapping[Any, Any] | pd.Series,
    npermutations: int = 10_000,
    rng: RNGSeed = None,
) -> pd.DataFrame:
    """Summarize homoplasy and test discrete trait structure on a fixed topology.

    Parameters
    ----------
    tree : ToyTree
        Tree on which to study one unordered discrete character. Only topology
        matters; rooting and branch units do not affect the result. Every edge,
        including zero-length edges, can carry a change. Multifurcations are
        treated as hard polytomies and never resolved to improve the score.
    trait : str, Mapping, or pandas.Series
        Stored tip feature name or complete labeled observations. Exact unique
        tip names, non-Boolean integer node indices, and member Nodes identify
        tips; observations are aligned in tip index order. Missing values,
        nonfinite numeric states, duplicate identities, internal/foreign nodes,
        and unhashable states are errors. Hashable tuples are atomic states.
        '?' and '-' are ordinary labels; IUPAC ambiguity is not expanded.
        Arrays, DataFrames, and missing-state marginalization are unsupported.
    npermutations : int, default=10000
        Nonnegative, non-Boolean count of tip-state shuffles, preserving state
        frequencies. Zero returns descriptive indices with missing null means
        and p-values. Bounded internal batches limit workspace and do not change
        the random stream. Runtime increases with tips, states, and this count.
    rng : int, numpy.random.SeedSequence, numpy.random.Generator, or None
        Simulation RNG contract: integer seeds repeat a stream; a supplied
        Generator is consumed in place. Boolean and negative seeds are invalid.
        Each requested permutation consumes one Generator.permutation call,
        including characters whose score cannot vary. Zero consumes no draws.

    Returns
    -------
    pandas.DataFrame
        Rows are fitch_parsimony_score, CI, RI, RCI; columns are observed,
        null_mean, p_value_greater, p_value_less, signal_tail. The historical
        score row name is retained, although exact equal-cost Sankoff scoring
        also supports polytomies. Metadata in attrs reports npermutations,
        null_model, min_steps, max_steps, nstates, parsimony_informative,
        polytomy_mode, and undefined_reasons. No input or node features change.

    Notes
    -----
    Let s be the minimum changes on this tree, m=K-1 for K observed states,
    and g=n-max(state frequency). CI=m/s measures fit relative to the smallest
    possible score. RI=(g-s)/(g-m) measures retained fit between the lower and
    upper step bounds. RCI=CI*RI combines them; it does not generally normalize
    away differences among datasets, taxon counts, or state frequencies.

    CI is NaN when s=0, and RI is NaN when g=m. Undefined indices also have NaN
    null means and p-values. Constant and singleton-only characters can still
    have valid score tests, with both inclusive tails equal to one when all
    permutations tie. CI=1 alone does not establish informative shared ancestry.

    P-values use (exceedances+1)/(npermutations+1), with ties included. Low scores
    and high defined indices indicate structure relative to random assignment
    of the same state counts. At fixed counts these indices are monotone
    transformations of the score; their matching signal tests are not
    independent evidence. Select the scientific tail before inspecting results.
    The null assumes exchangeable tip labels and conditions on this topology.
    The score is a minimum, not the actual historical event count. No tree
    inference, transition-rate fitting, weighted/ordered costs, or ancestral
    uncertainty is provided. Use fit_discrete_ctmc for a branch-length model.

    Raises
    ------
    TypeError, ValueError
        Invalid observations, identities, tree, or permutation count.
    ToytreeError
        Invalid RNG input under the shared simulation contract.

    Examples
    --------
    >>> tree = toytree.tree('((a,b),(c,d));')
    >>> result = tree.pcm.consistency_and_retention_indices(
    ...     dict(zip('abcd', 'AABB')), npermutations=999, rng=42)
    >>> result.loc['CI', 'observed']
    1.0

    References
    ----------
    Kluge and Farris (1969), doi:10.1093/sysbio/18.1.1.
    Fitch (1971), doi:10.1093/sysbio/20.4.406.
    Sankoff (1975), doi:10.1137/0128004.
    Farris (1989), doi:10.1111/j.1096-0031.1989.tb00573.x.
    """
    if (
        isinstance(npermutations, (bool, np.bool_))
        or not isinstance(npermutations, Integral)
        or npermutations < 0
    ):
        raise ValueError("npermutations must be a nonnegative integer.")
    npermutations = int(npermutations)
    generator = get_rng(rng)
    trait = convert_trait_to_idx_dict(tree, trait)
    m, g = _get_parsimony_step_bounds(trait)
    encoded = _encode(trait)
    scores = np.empty(npermutations, dtype=np.int32)
    if m == g:
        score = m
        scores.fill(m)
        for _ in range(npermutations):
            generator.permutation(encoded)
    else:
        batch = min(
            _MAX_BATCH,
            max(1, npermutations),
            max(
                1,
                _WORKSPACE_BYTES
                // (tree.nnodes * (m + 1) * np.dtype(np.int32).itemsize),
            ),
        )
        scorer = _SankoffScorer(tree, m + 1, batch)
        score = int(scorer.score(encoded[None, :])[0])
        for start in range(0, npermutations, batch):
            count = min(batch, npermutations - start)
            assignments = np.stack(
                [generator.permutation(encoded) for _ in range(count)]
            )
            scores[start : start + count] = scorer.score(assignments)
    ci, ri, rci = _get_ci_ri_rci(score, m, g)
    if scores.size and (scores.min() < m or scores.max() > g):
        raise RuntimeError("Permuted parsimony scores violate theoretical step bounds.")
    null_ci = m / scores if m else np.full(npermutations, np.nan)
    null_ri = (g - scores) / (g - m) if g > m else np.full(npermutations, np.nan)
    rows = []
    for observed, null, tail in zip(
        (score, ci, ri, rci),
        (scores, null_ci, null_ri, null_ci * null_ri),
        ("less", "greater", "greater", "greater"),
    ):
        greater, less = _permutation_pvalues(observed, null)
        mean = float(null.mean()) if null.size and np.isfinite(null).all() else np.nan
        rows.append((float(observed), mean, greater, less, tail))
    result = pd.DataFrame(
        rows,
        index=pd.Index(_PARSIMONY_ROWS, name="statistic"),
        columns=[
            "observed",
            "null_mean",
            "p_value_greater",
            "p_value_less",
            "signal_tail",
        ],
    )
    reasons = {}
    if score == 0:
        reasons["CI"] = "No observed changes: m/s is 0/0."
    if g == m:
        reasons["RI"] = "Step bounds coincide: (g-s)/(g-m) is 0/0."
    if reasons:
        reasons["RCI"] = "At least one component index is undefined."
    result.attrs.update(
        npermutations=npermutations,
        null_model="tip_state_permutation_preserving_state_counts",
        min_steps=m,
        max_steps=g,
        nstates=m + 1,
        parsimony_informative=g > m,
        polytomy_mode="hard",
        undefined_reasons=reasons,
    )
    return result
