"""Column bootstrap of sequence-distance trees with explicit replicate accounting."""

import warnings
from collections.abc import Mapping

import numpy as np
import pandas as pd

from toytree.utils import ToytreeError

from .bionj import bionj_tree
from .consensus import consensus_tree
from ._split_support import map_split_support
from .neighbor_joining import neighbor_joining_tree
from .sequence_distance import sequence_distance_matrix
from toytree.core.alignment import Alignment
from .sequence_likelihood import sequence_distance_matrix_ml

__all__ = ["bootstrap_sequence_tree"]


def bootstrap_sequence_tree(
    alignment,
    *,
    nreplicates=100,
    method="bionj",
    distance_method="correction",
    distance_kwargs=None,
    seed=None,
    min_freq=0.5,
    on_failure="raise",
):
    """Resample alignment columns and summarize NJ/BIONJ unrooted splits.

    Resample the original number of columns with replacement, using the same
    indices for every taxon. This assumes exchangeable sites; it is not a block,
    locus, or parametric bootstrap. At least three taxa and one site are required.
    A seed gives reproducible draws; a supplied NumPy Generator is advanced.

    distance_method='correction' uses sequence_distance_matrix; 'likelihood'
    uses sequence_distance_matrix_ml. distance_kwargs forwards model, deletion,
    ambiguity and model parameters. full/on_invalid are managed internally and
    cannot be supplied. Empirical frequencies are reestimated in each replicate;
    supplied frequencies and all substitution parameters stay fixed.

    method is 'nj' or 'bionj'. Signed inferred lengths are retained in replicate
    trees; their counts are reported with one summary warning. Consensus uses
    topology-only copies (unit lengths) so negative estimates neither disappear
    nor selectively remove replicates. Its lengths are unit drawing lengths,
    not averaged substitution lengths. Tips/root have no inferred split support.
    min_freq follows consensus_tree (inclusive threshold, default .5).

    Always return a dictionary: consensus (ToyTree or None), trees (successful
    replicate ToyTrees), replicates (one row per requested draw), n_requested,
    n_successful, n_failed, support_denominator, support_conditional_on_success,
    method, distance_method, min_freq. Replicate rows record zero-based replicate
    index, success, error, negative_edges and captured warnings.

    on_failure='raise' raises after collecting failures. 'report' returns all
    records and warns once. Support then uses successful replicates only and is
    explicitly conditional on success: failed replicates are not evidence against
    a split. If all fail, consensus is None. No replacement draws are generated.
    Bootstrap support measures resampling stability, not a posterior probability
    or protection against alignment/model errors. Failed/negative results should
    be inspected before interpretation.
    """
    if (
        isinstance(nreplicates, (bool, np.bool_))
        or not isinstance(nreplicates, (int, np.integer))
        or nreplicates < 1
    ):
        raise ToytreeError("nreplicates must be a positive integer.")
    if method not in ("nj", "bionj"):
        raise ToytreeError("method must be 'nj' or 'bionj'.")
    if distance_method not in ("correction", "likelihood"):
        raise ToytreeError("distance_method must be 'correction' or 'likelihood'.")
    if on_failure not in ("raise", "report"):
        raise ToytreeError("on_failure must be 'raise' or 'report'.")
    if (
        isinstance(min_freq, (bool, np.bool_))
        or not isinstance(min_freq, (int, float, np.integer, np.floating))
        or not np.isfinite(min_freq)
        or not 0 <= min_freq <= 1
    ):
        raise ToytreeError("min_freq must lie in [0, 1].")
    if distance_kwargs is not None and not isinstance(distance_kwargs, Mapping):
        raise ToytreeError("distance_kwargs must be a mapping.")
    kwargs = dict(distance_kwargs or {})
    if {"full", "on_invalid"} & kwargs.keys():
        raise ToytreeError("Bootstrap manages full and on_invalid internally.")
    distance = (
        sequence_distance_matrix
        if distance_method == "correction"
        else sequence_distance_matrix_ml
    )
    joining = bionj_tree if method == "bionj" else neighbor_joining_tree
    source = alignment if isinstance(alignment, Alignment) else Alignment(alignment)
    if source.nseqs < 3:
        raise ToytreeError("Bootstrap NJ/BIONJ requires at least three taxa.")
    # Validate options before starting; reuse immutable data across draws.
    with warnings.catch_warnings(record=True):
        distance(source, on_invalid="nan", **kwargs)
    try:
        rng = np.random.default_rng(seed)
    except (ValueError, TypeError) as exc:
        raise ToytreeError("seed must initialize a NumPy Generator.") from exc
    trees, rows = [], []
    for replicate in range(nreplicates):
        columns = rng.integers(0, source.nsites, size=source.nsites)
        sampled = source.select_sites(columns)
        error, negative = "", 0
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                matrix = distance(sampled, **kwargs)
                tree = joining(matrix, negative_edges="allow")
            except ToytreeError as exc:
                error = str(exc)
            else:
                negative = sum(n.dist < 0 for n in tree[:-1])
                trees.append(tree)
        rows.append(
            (
                replicate,
                not bool(error),
                error,
                negative,
                tuple(str(w.message) for w in caught),
            )
        )
    nfailed = nreplicates - len(trees)
    if nfailed and on_failure == "raise":
        first = next(row for row in rows if not row[1])
        raise ToytreeError(
            f"{nfailed}/{nreplicates} bootstrap replicates failed; "
            f"first replicate {first[0]}: {first[2]}. "
            "Use on_failure='report' to inspect all replicate records."
        )
    consensus = None
    if trees:
        topology_copies = []
        for tree in trees:
            copy = tree.copy()
            for node in copy:
                node._dist = 0.0 if node.is_root() else 1.0
            copy._update()
            topology_copies.append(copy)
        consensus = consensus_tree(topology_copies, min_freq=min_freq)
        # Consensus's distance summaries describe artificial unit lengths;
        # remove them so they cannot be mistaken for evolutionary estimates.
        for node in consensus:
            node._dist = 0.0 if node.is_root() else 1.0
            for feature in tuple(node.__dict__):
                if feature.startswith("dist_"):
                    delattr(node, feature)
        consensus._update()
        consensus = map_split_support(consensus, trees)
    negative_replicates = sum(row[3] > 0 for row in rows)
    if nfailed or negative_replicates:
        warnings.warn(
            f"Bootstrap: {len(trees)}/{nreplicates} successful replicates; "
            f"{nfailed} failed, {negative_replicates} with negative edges. "
            "Split support uses successful replicates; inspect replicates.",
            UserWarning,
            stacklevel=2,
        )
    return dict(
        consensus=consensus,
        trees=trees,
        replicates=pd.DataFrame(
            rows,
            columns=["replicate", "success", "error", "negative_edges", "warnings"],
        ),
        n_requested=int(nreplicates),
        n_successful=len(trees),
        n_failed=nfailed,
        support_denominator=len(trees),
        support_conditional_on_success=bool(nfailed),
        method=method,
        distance_method=distance_method,
        min_freq=float(min_freq),
    )
