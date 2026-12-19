#!/usr/bin/env python

"""Functions for finding/estimating the root of a tree.

Methods
-------
- root_on_midpoint
- root_on_balanced_midpoint
- root_on_minimal_ancestor_deviations
# - root_on_minimal_duplication_loss_score(species_tree, gene_tree)

References
----------
- Farris, J. S. Estimating phylogenetic trees from distance matrices.
  Am. Nat. 106, 645–668 (1972).
- Tria, F., Landan, G. & Dagan, T. Phylogenetic rooting using
  minimal ancestor deviation. Nat Ecol Evol 1, 0193 (2017).
  https://doi.org/10.1038/s41559-017-0193
- ...
"""

import itertools
from typing import Dict, Optional, Sequence, TypeVar, Union

import numpy as np
import pandas as pd
from loguru import logger

from toytree import Node, ToyTree
from toytree.core.apis import TreeModAPI, add_subpackage_method
from toytree.infer.src.dlc_reconcile import _validate_inputs, reconcile_gene_tree_dlc
from toytree.mod._src.root_unroot import Rooter, _unroot, _validate_rooting_lengths
from toytree.utils import ToytreeError

from ._rooting_validation import (
    boolean,
    clock_cv,
    score_options,
)
from ._rooting_validation import (
    edge_features as validate_edges,
)
from ._validation import commit_tree, finite_nonnegative

Query = TypeVar("Query", str, int, Node)

__all__ = [
    "root_on_midpoint",
    "root_on_balanced_midpoint",
    "root_on_minimal_ancestor_deviation",
    "root_on_minimal_dlc",
]


@add_subpackage_method(TreeModAPI)
def root_on_balanced_midpoint(
    tree: ToyTree,
    inplace: bool = False,
    edge_features: Optional[Sequence[str]] = None,
    tolerance: float = 1e-6,
) -> ToyTree:
    """Return ToyTree rooted on the balanced midpoint.

    Rooting on the "balanced midpoint" assumes a clock-like evol. rate
    (i.e., branch lengths are proportional to elapsed time for contemporaneous
    tips) and may yield odd results
    when this assumption is violated. Minimizing the maximum tip distance
    solves the tree-center problem, whose solution is the diameter midpoint.
    This compatibility method delegates to root_on_midpoint; it is not a
    distinct, outlier-resistant estimator.

    Parameters
    ----------
    tree: ToyTree
        Tree that will be (re-)rooted.
    inplace: bool
        If True then the input tree object is modified and returned,
        else a copy of the tree is modified and returned.
    edge_features: Sequence[str]
        One or more Node features that should be treated as a feature
        of its edge, not the Node itself. On rooting, edge features
        are re-polarized, to apply to the correct Node. The 'dist'
        and 'support' features are always treated as edge features.
        Add additional edge features here. See docs for example.
    tolerance: float
        Positive finite compatibility argument. The shared implementation
        locates the midpoint directly, without iterative optimization.

    Example
    -------
    >>> tree = toytree.rtree.unittree(10).unroot()
    >>> rtree = tree.mod.root_on_balanced_midpoint()
    """
    if isinstance(tolerance, (bool, np.bool_)) or not np.isscalar(tolerance):
        raise ToytreeError("tolerance must be finite and positive.")
    try:
        valid = np.isfinite(float(tolerance)) and float(tolerance) > 0
    except (TypeError, ValueError):
        valid = False
    if not valid:
        raise ToytreeError("tolerance must be finite and positive.")
    return root_on_midpoint(tree, inplace=inplace, edge_features=edge_features)


@add_subpackage_method(TreeModAPI)
def root_on_midpoint(
    tree: ToyTree,
    inplace: bool = False,
    edge_features: Optional[Sequence[str]] = None,
) -> ToyTree:
    """Return ToyTree rooted halfway along the longest tip-to-tip path.

    Rooting on the "midpoint" assumes a clock-like evolutionary rate
    (i.e., branch lengths are proportional to elapsed time for contemporaneous
    tips) and may yield odd results
    when this assumption is violated. This algorithm calculates the
    pairwise path length between all tips in an unrooted tree and roots
    on the midpoint of the longest path.

    Note
    ----
    Branch lengths must be finite and non-negative, with at least one
    positive edge. Rate heterogeneity can move the midpoint away from the
    biological root. Balanced midpoint uses the same tree-center objective.

    Parameters
    ----------
    tree: ToyTree
        Tree that will be (re-)rooted.
    inplace: bool
        If True then the input tree object is modified and returned,
        else a copy of the tree is modified and returned.
    edge_features: Sequence[str]
        One or more Node features that should be treated as a feature
        of its edge, not the Node itself. On rooting, edge features
        are re-polarized, to apply to the correct Node. The 'dist'
        and 'support' features are always treated as edge features.
        Add additional edge features here. See docs for example.

    References
    ----------
    - Farris, J. S. Estimating phylogenetic trees from distance
    matrices. Am. Nat. 106, 645–668 (1972).

    Example
    -------
    >>> tree = toytree.rtree.unittree(10).unroot()
    >>> rtree = tree.mod.root_on_midpoint()
    """
    boolean(inplace, "inplace")
    edge_features = validate_edges(tree, edge_features)
    _validate_rooting_lengths(tree, informative=True)
    if tree.ntips < 2:
        raise ToytreeError("Midpoint rooting requires at least two tips.")
    dmat = tree.distance.get_tip_distance_matrix()
    if not np.isfinite(dmat).all():
        raise ToytreeError("Tip distances overflowed; rescale branch lengths.")
    i, j = np.unravel_index(np.argmax(dmat), dmat.shape)
    remaining = float(dmat[i, j]) / 2.0
    path = list(tree.distance.get_node_path(int(i), int(j)))
    for left, right in zip(path, path[1:]):
        child = left if left.up is right else right
        length = child.dist
        if remaining <= length:
            position = remaining if child is left else length - remaining
            return tree.root(
                child.idx,
                root_dist=position,
                inplace=inplace,
                edge_features=edge_features,
            )
        remaining -= length
    raise ToytreeError("Could not locate the midpoint on the diameter path.")


@add_subpackage_method(TreeModAPI)
def root_on_minimal_ancestor_deviation(
    tree: ToyTree,
    *query: Query,
    inplace: bool = False,
    return_stats: bool = False,
    min_dist: float = 1e-12,
    store_scores: bool = True,
    prefix: Optional[str] = None,
    overwrite_features: bool = False,
    edge_features: Optional[Sequence[str]] = None,
) -> Union[ToyTree, tuple[ToyTree, Dict[str, float]]]:
    """Return ToyTree rooted on edge that minimizes ancestor deviations.

    The minimal ancestor deviation (MAD) rooting method attempts to
    accommodate the effect of rate heterogeneity on branch lengths when
    rooting a tree by branch length information. This is done by using
    pairwise topological and metric information in unrooted trees. It
    assumes that branch lengths are additive and that tips (OTUs) are
    contemporaneous in time (i.e., tip height variation results from
    rate heterogeneity). This method evaluates the deviations of the
    global midpoint root position from each pairwise midpoint rooting
    position and minimizes it.

    Parameters
    ----------
    tree: ToyTree
        A tree with branch lengths on which to infer a MAD rooting.
    query: int, str or Node
        Optional. Select one or more Nodes by int idx label, str name,
        or Node object to specify a branch on which to root. By default
        this is left empty and the optimal rooting is returned. But if
        you wish to obtain a tree rooted on an alternative edge then
        this will still use the MAD algorithm to minimize ancestral
        deviations to find the optimal node position on that edge.
    inplace: bool
        If True return the input tree modified, else return a modified
        copy of the tree.
    return_stats: bool
        If True the returned value is a (ToyTree, Dict) instead of just
        a ToyTree and the Dict contains the 'root_ambiguity_index' and
        the root-to-tip distance coefficient of variation. Note: edge features MAD
        and MAD_root_prob are saved only when store_scores=True.
    store_scores: bool
        Save scores as edge features (default True). False leaves existing score
        fields untouched. The CLI defaults to False unless --store-scores is set.
    prefix: str or None
        Prefix generated names with PREFIX_; requires store_scores=True.
    overwrite_features: bool
        Explicitly replace score fields and metadata; otherwise collisions raise.
    min_dist: float
        Zero length edges use a min_dist value of default=1e-12 to
        prevent division by zero errors.
    edge_features: Sequence[str]
        One or more Node features that should be treated as a feature
        of its edge, not the Node itself. On rooting, edge features
        are re-polarized, to apply to the correct Node. The 'dist'
        and 'support' features are always treated as edge features.
        Add additional edge features here. See docs for example.

    Note
    ----
    With store_scores=True, returns MAD and MAD_root_prob mapped to each
    Node as an edge_feature. These represent the minimum ancestor
    deviations if the tree is rooted on each edge, and normalized weights
    proportional to (1 - MAD). These are descriptive weights, not posterior
    probabilities or calibrated confidence. Both basal edges repeat the
    score of one unrooted split. Undefined normalized weights are NaN.

    Zero pairwise distances are regularized with min_dist for scoring;
    the returned tree retains its original branch lengths. The global
    minimum and ambiguity index describe the full search, even when query
    selects another edge; root_clock_coefficient_of_variation describes
    the returned root (percentage, sample standard deviation).

    Examples
    --------
    >>> tree = toytree.rtree.unittree(4, seed=123).unroot()
    >>> names = dict(zip(range(tree.nnodes), "abcdCA"))
    >>> tree.set_node_data("name", names, inplace=True)
    >>> tree.set_node_data('dist', {'b': 1, 'd': 4, 'C': 1}, default=3, inplace=True)
    >>> rtree, stats = root_on_minimal_ancestor_deviation(tree, return_stats=True)
    >>> rtree.draw('p', node_sizes=18, node_labels="MAD")
    >>> print(stats)

    Reference
    ---------
    - Tria, F., Landan, G. & Dagan, T. Phylogenetic rooting using
    minimal ancestor deviation. Nat Ecol Evol 1, 0193 (2017).
    https://doi.org/10.1038/s41559-017-0193
    """
    boolean(inplace, "inplace")
    edge_features = validate_edges(tree, edge_features)
    _validate_rooting_lengths(tree, informative=True)
    if tree.ntips < 3:
        raise ToytreeError("MAD rooting requires at least three tips.")
    if not tree.is_bifurcating(include_root=False) or len(tree.treenode.children) > 3:
        raise ToytreeError(
            "MAD requires a binary tree; do not resolve biological "
            "polytomies arbitrarily."
        )
    try:
        if isinstance(min_dist, (bool, np.bool_)) or not np.isscalar(min_dist):
            raise ValueError
        min_dist = float(min_dist)
        if not np.isfinite(min_dist) or min_dist <= 0:
            raise ValueError
    except (TypeError, ValueError) as exc:
        raise ToytreeError("min_dist must be finite and positive.") from exc
    boolean(return_stats, "return_stats")
    names = score_options(tree, "MAD", store_scores, prefix, overwrite_features)
    original = tree
    selected_indices = None
    if query:
        selected = Rooter(tree, *query).node
        if selected.is_root():
            raise ToytreeError("Select an edge rather than the root node.")
        selected_indices = [n.idx for n in selected.get_leaves()]
    # Work on a copy so failures never partially unroot the caller's tree.
    tree = tree.copy()
    selected_tips = {tree[i] for i in selected_indices} if selected_indices else None
    if store_scores and overwrite_features:
        tree.remove_features(*names, inplace=True)
    tree.edge_features |= set(
        [edge_features] if isinstance(edge_features, str) else (edge_features or [])
    )
    _unroot(tree, inplace=True)

    # warn user about zero len edges
    zero_len_edges = sum(1 for i in tree[:-1] if i._dist < min_dist)
    if zero_len_edges:
        logger.warning(
            f"Using min_dist {min_dist} for {zero_len_edges} zero len edges in tree."
        )

    # get pairwise dist matrix w/ min_dist for zero len edges
    dmat = tree.distance.get_node_distance_matrix()
    if not np.isfinite(dmat).all():
        raise ToytreeError("Node distances overflowed; rescale branch lengths.")
    dmat[dmat < min_dist] = min_dist
    dmat[np.diag_indices_from(dmat)] = 0.0

    # store paths between pairs of tips, {(0, 2): [1, 5, 2]... }
    paths = {}
    for path in itertools.combinations(range(tree.ntips), 2):
        node_path = tree.distance.get_node_path(*path)
        paths[path] = [i.idx for i in node_path][1:-1]
        paths[path[::-1]] = paths[path][::-1]

    # get npairs and a dict to store the Rbranch statistics
    npairs = int((tree.ntips * (tree.ntips - 1)) / 2)
    rij_dict = {}

    # iterate over (idx, jdx) edges separating (seti, setj) tip sets.
    inodes = tree.iter_edges()
    ibiparts = tree.enum._iter_bipartition_sets(
        feature="idx", include_singleton_partitions=True
    )
    for (node_i, node_j), (seti, setj) in zip(inodes, ibiparts):
        # get .idx label of nodes idx,jdx representing the edge
        idx = node_i._idx
        jdx = node_j._idx
        dij = dmat[idx, jdx]

        # iterate over tips descended from the two clades split by the new root
        # and calculate rho as the relative position of root node on the edge.
        rho_top = 0
        rho_bot = 0
        for tipb in seti:
            for tipc in setj:
                dbc = dmat[tipb, tipc]
                dbi = dmat[tipb, idx]
                rho_top += (dbc - (2 * dbi)) * (dbc**-2)
                rho_bot += (2 * dij) * (dbc**-2)

        # the relative position of root on edge (idx, jdx) constrained in [0, 1]
        if not np.isfinite(rho_top) or not np.isfinite(rho_bot) or rho_bot <= 0:
            raise ToytreeError(
                "MAD calculation is numerically undefined; rescale lengths or min_dist."
            )
        rho = rho_top / rho_bot
        rho_i = min(max(0, rho), 1)

        # distance from i or j to ancestor
        dio = dmat[idx, jdx] * rho_i

        # get sum sq rel deviation for this rooting over all tip pairs
        relative_deviations = np.zeros(npairs)
        pidx = 0

        # iterate over pairs of tips both in seti
        for tipb, tipc in itertools.combinations(seti, 2):
            dbc = dmat[tipb, tipc]
            aidx = max(paths[(tipb, tipc)])
            dab = dmat[tipb, aidx]
            relative_deviations[pidx] = abs(((2 * dab) / dbc) - 1)
            pidx += 1

        # iterate over pairs of tips both in setj above jdx
        above_j = setj - set(i._idx for i in node_j.iter_descendants())
        for tipb, tipc in itertools.combinations(above_j, 2):
            dbc = dmat[tipb, tipc]
            aidx = min(paths[(tipb, tipc)], key=lambda x: dmat[jdx, x])
            dab = dmat[tipb, aidx]
            relative_deviations[pidx] = abs(((2 * dab) / dbc) - 1)
            pidx += 1

        # iterate over pairs of tips both in setj below jdx
        below_j = setj - above_j
        for tipb, tipc in itertools.combinations(below_j, 2):
            dbc = dmat[tipb, tipc]
            aidx = max(paths[(tipb, tipc)])
            dab = dmat[tipb, aidx]
            relative_deviations[pidx] = abs(((2 * dab) / dbc) - 1)
            pidx += 1

        # iterate over pairs of tips both in setj but split above and below jdx
        for tipb, tipc in itertools.product(below_j, above_j):
            dbc = dmat[tipb, tipc]
            aidx = jdx
            dab = dmat[tipb, aidx]
            relative_deviations[pidx] = abs(((2 * dab) / dbc) - 1)
            pidx += 1

        # iterate over pairs spanning the root (idx, jdx) split
        for tipb, tipc in itertools.product(seti, setj):
            dbc = dmat[tipb, tipc]
            aidx = idx
            dab = dmat[tipb, aidx] + dio
            relative_deviations[pidx] = abs(((2 * dab) / dbc) - 1)
            pidx += 1

        # make sum-squares into root-mean-square and save to rij_dict
        rbranch = np.sqrt(np.mean(relative_deviations**2))

        if not np.isfinite(rbranch):
            raise ToytreeError(
                "MAD calculation is numerically undefined; rescale branch lengths."
            )

        # warn user if rbranch exceeds 1.
        if rbranch > 1:
            constrained_rbranch = min(max(0, rbranch), 1)
            logger.warning(
                f"edge {idx, jdx} MAD={rbranch:.2f} outlier "
                f"constrained to {constrained_rbranch:.0f}"
            )
            rbranch = constrained_rbranch
        # logger.debug(f"edge {idx, jdx} rho={rho_i:.3f} R={rbranch:.4f}")
        rij_dict[(idx, jdx, rho_i)] = rbranch

    # root ambiguity index is ratio of best to second best
    r_sorted = sorted(rij_dict, key=lambda x: rij_dict[x])
    best, second = rij_dict[r_sorted[0]], rij_dict[r_sorted[1]]
    root_ambiguity_index = best / second if second > 0 else 1.0

    # warn user if equally likely rootings
    if root_ambiguity_index == 1:
        logger.warning(
            ">1 optimal rootings exist. "
            + (
                f"Inspect {names[0]} and {names[1]} for alternative rootings."
                if store_scores
                else "Use store_scores=True (--store-scores) to inspect alternatives."
            )
        )

    # select node to root the tree on. Choose the optimal MAD edge.
    if not query:
        ridx, uidx, rho_i = r_sorted[0]

    # or, root on user-selected edge which may not be the optimal
    else:
        # Leaf objects survive unrooting; names need not be unique.
        complement = set(tree[: tree.ntips]) - selected_tips
        candidates = [n for n in tree[:-1] if set(n.get_leaves()) == selected_tips]
        if not candidates:
            candidates = [n for n in tree[:-1] if set(n.get_leaves()) == complement]
        root_node = candidates[0]
        if root_node.is_root():
            raise ToytreeError(
                f"Cannot root on current root {root_node}, select another Node."
            )
        ridx = root_node._idx

        # find the rho value for this edge rooting
        for edge in r_sorted:
            if edge[0] == ridx:
                _, _, rho_i = edge

    # set values to Nodes
    root_probs = {}
    mads = {}
    summed = sum(1 - i for i in rij_dict.values())
    for edge, value in rij_dict.items():
        nidx, _, _ = edge
        mads[nidx] = value
        root_probs[nidx] = (1 - value) / summed if summed > 0 else np.nan
    if store_scores:
        tree.set_node_data(
            names[0],
            mads,
            edge=True,
            metadata={
                "notes": {"method": "MAD", "meaning": "minimum ancestor deviation"}
            },
            inplace=True,
        )
        tree.set_node_data(
            names[1],
            root_probs,
            edge=True,
            metadata={
                "notes": {
                    "method": "MAD",
                    "meaning": (
                        "normalized 1 - MAD; "
                        "descriptive weights, not posterior probabilities"
                    ),
                }
            },
            inplace=True,
        )

    # root the tree
    tree.root(
        ridx,
        root_dist=tree[ridx]._dist * rho_i,
        edge_features=edge_features,
        inplace=True,
    )

    # clock-likeness of inferred root position is described by the root
    # clock coefficient of variation on the new rooted tree. Note the
    # usage of ddof=1 to match the results of Tria et al.
    dmat = tree.distance.get_node_distance_matrix()
    dists = np.array([dmat[i, tree.treenode._idx] for i in range(tree.ntips)])
    root_clock_coefficient_of_variation = clock_cv(dists, ddof=1)
    stats = dict(
        minimal_ancestor_deviation=rij_dict[r_sorted[0]],
        root_ambiguity_index=root_ambiguity_index,
        root_clock_coefficient_of_variation=root_clock_coefficient_of_variation,
    )
    if inplace:
        commit_tree(original, tree)
        tree = original
    if return_stats:
        return tree, stats
    return tree


@add_subpackage_method(TreeModAPI)
def root_on_minimal_dlc(
    tree: ToyTree,
    species_tree: ToyTree,
    imap: Optional[Dict[str, str]] = None,
    *,
    inplace: bool = False,
    return_stats: bool = False,
    store_scores: bool = False,
    prefix: Optional[str] = None,
    overwrite_features: bool = False,
    weight_duplications: float = 3.0,
    weight_losses: float = 1.0,
    weight_coalescences: float = 0.0,
    edge_features: Optional[Sequence[str]] = None,
) -> Union[ToyTree, tuple[ToyTree, Dict[str, object]]]:
    """Return gene tree rooted on edge minimizing weighted DLC reconciliation score.

    This method roots the input gene tree by testing all rootable edges on the
    unrooted gene topology and selecting the edge with minimal weighted DLC
    cost against a rooted species tree. Counts use deterministic LCA mapping,
    not a full DLCpar optimization or a probabilistic DLC model. The default
    extra-lineage weight is zero. Ties are broken by root-to-tip coefficient
    of variation, then candidate index, and the selected edge is bisected.
    DLC_root_prob stores equal weight on tied minimum-cost candidates, not
    posterior probabilities. score_table edge indices refer to the unrooted
    search tree, not the returned tree.

    Parameters
    ----------
    tree: ToyTree
        Gene tree to root. The tree can be rooted or unrooted; rooting search
        is always done on the unrooted topology.
    species_tree: ToyTree
        Rooted species tree used for reconciliation scoring.
    imap: Dict[str, str] or None
        Mapping from gene-tree tip labels to species-tree tip labels. If None,
        exact tip-name matching is used when possible.
    inplace: bool
        If True modify and return the input tree, else return a modified copy.
    return_stats: bool
        If True return `(tree, stats)` where `stats` includes per-edge scores.
    store_scores: bool
        If True write per-edge score features (`DLC`, `DLC_root_prob`) onto
        the returned tree as edge features.
    weight_duplications: float
        Weight on duplication count in objective.
    weight_losses: float
        Weight on loss count in objective.
    weight_coalescences: float
        Weight on extra-lineage (coalescence) count in objective.
    prefix: str or None
        Prefix generated score names with PREFIX_. Requires store_scores=True.
    overwrite_features: bool
        Replace existing score fields and their metadata explicitly. Otherwise
        attribute or metadata collisions raise before the search.
    edge_features: Sequence[str]
        Additional edge features to preserve/re-polarize on rooting.
    """
    boolean(inplace, "inplace")
    boolean(return_stats, "return_stats")
    names = score_options(tree, "DLC", store_scores, prefix, overwrite_features)
    edge_features = validate_edges(tree, edge_features)
    _validate_rooting_lengths(tree)
    if tree.ntips < 3:
        raise ToytreeError("DLC rooting requires at least three tips.")
    weight_duplications = finite_nonnegative(weight_duplications, "weight_duplications")
    weight_losses = finite_nonnegative(weight_losses, "weight_losses")
    weight_coalescences = finite_nonnegative(weight_coalescences, "weight_coalescences")

    if imap is None:
        imap = {name: name for name in tree.get_tip_labels()}

    # We always search on unrooted topology, regardless of current root state.
    search_tree = tree.unroot()

    # Candidate edges are represented by descendant-node idx labels.
    candidates = list(range(search_tree.nnodes - 1))
    # Validate reconciliation inputs once before enumerating candidate costs.
    _validate_inputs(
        search_tree.root(candidates[0]), species_tree, imap, check_binary=False
    )
    rows = []
    best_score = np.inf
    for edge_idx in candidates:
        rooted = search_tree.root(edge_idx, root_dist=None, inplace=False)
        recon = reconcile_gene_tree_dlc(
            rooted,
            species_tree,
            imap=imap,
            inplace=False,
            return_data=False,
        )
        summ = recon["summary"]
        dups = float(summ["duplications"])
        losses = float(summ["losses"])
        coals = float(summ["coalescences"])
        score = (
            weight_duplications * dups
            + weight_losses * losses
            + weight_coalescences * coals
        )

        if not np.isfinite(score):
            raise ToytreeError("DLC score overflowed; reduce the weights.")

        # Secondary tie-break criterion: minimize root-to-tip CV (clock-likeness).
        dmat = rooted.distance.get_node_distance_matrix()
        if not np.isfinite(dmat).all():
            raise ToytreeError("DLC path distances overflowed; rescale branch lengths.")
        rdists = np.array(
            [dmat[i, rooted.treenode.idx] for i in range(rooted.ntips)], dtype=float
        )
        cv = clock_cv(rdists, ddof=0)

        rows.append(
            {
                "edge_idx": int(edge_idx),
                "duplications": int(dups),
                "losses": int(losses),
                "coalescences": int(coals),
                "score": float(score),
                "root_clock_cv": cv,
            }
        )
        best_score = min(best_score, score)

    table = (
        pd.DataFrame(rows)
        .sort_values(
            by=["score", "root_clock_cv", "edge_idx"],
            ascending=[True, True, True],
        )
        .reset_index(drop=True)
    )
    best_rows = table[
        np.isclose(table["score"].to_numpy(dtype=float), best_score, rtol=1e-12, atol=0)
    ]
    best_rows = best_rows.sort_values(
        ["root_clock_cv", "edge_idx"], ascending=[True, True]
    ).reset_index(drop=True)
    best_edge_idx = int(best_rows.iloc[0]["edge_idx"])
    tied_best_edge_idxs = [int(i) for i in best_rows["edge_idx"].to_list()]

    # Apply chosen root to the return tree (inplace or copied).
    retree = tree.copy()
    if store_scores and overwrite_features:
        retree.remove_features(*names, inplace=True)
    retree.edge_features |= set(
        [edge_features] if isinstance(edge_features, str) else (edge_features or [])
    )
    retree.unroot(inplace=True)

    # Optionally cache all candidate edge scores before rooting so feature
    # values can be re-polarized as edge features by root().
    if store_scores:
        dlc_scores = {
            int(r.edge_idx): float(r.score) for r in table.itertuples(index=False)
        }
        prob = 1.0 / float(len(tied_best_edge_idxs))
        dlc_probs = {
            idx: (prob if idx in tied_best_edge_idxs else 0.0) for idx in dlc_scores
        }
        retree.set_node_data(
            names[0],
            dlc_scores,
            edge=True,
            metadata={
                "notes": {"method": "DLC", "meaning": "weighted reconciliation cost"}
            },
            inplace=True,
        )
        retree.set_node_data(
            names[1],
            dlc_probs,
            edge=True,
            metadata={
                "notes": {
                    "method": "DLC",
                    "meaning": (
                        "equal weights on tied "
                        "minimum-cost candidates; not posterior probabilities"
                    ),
                }
            },
            inplace=True,
        )

    ef = set(
        [edge_features] if isinstance(edge_features, str) else (edge_features or [])
    )
    if store_scores:
        ef |= set(names)
    retree.root(best_edge_idx, root_dist=None, edge_features=list(ef), inplace=True)

    stats = {
        "weights": {
            "duplications": float(weight_duplications),
            "losses": float(weight_losses),
            "coalescences": float(weight_coalescences),
        },
        "best_edge_idx": best_edge_idx,
        "best_score": float(best_rows.iloc[0]["score"]),
        "best_counts": {
            "duplications": int(best_rows.iloc[0]["duplications"]),
            "losses": int(best_rows.iloc[0]["losses"]),
            "coalescences": int(best_rows.iloc[0]["coalescences"]),
        },
        "n_candidates": int(table.shape[0]),
        "n_tied_best": int(best_rows.shape[0]),
        "tied_best_edge_idxs": tied_best_edge_idxs,
        "score_table": table,
    }
    if inplace:
        commit_tree(tree, retree)
        retree = tree
    if return_stats:
        return retree, stats
    return retree


if __name__ == "__main__":
    import toytree

    toytree.set_log_level("INFO")
    import numpy as np

    # tree = toytree.rtree.random_topology(6, seed=123).unroot()
    tree = toytree.rtree.birth_death_conditioned_tree(6, crown_age=1.0, seed=123).root(
        "r1"
    )
    # tree[5]._dist = 3.
    # tree = toytree.rtree.random_topology(5, seed=123).mod.ladderize()#.unroot()
    # tree.set_node_data('dist', {4: 5, 7: 3}, inplace=True)
    # tree.set_node_data('name', {5: "X", 6: "Y", 7: "Z"}, inplace=True)
    # tree.treenode.draw_ascii()
    # tree.write("/tmp/test.tree")
    c1, _, _ = tree.draw()
    c2, _, _ = tree.mod.root_on_midpoint().draw()
    c3, _, _ = root_on_balanced_midpoint(tree).draw()
    toytree.utils.show([c1, c2, c3], tmpdir="~")

    # test1 rtree 5-tips variable edgelens
    # tree = toytree.rtree.random_topology(5, seed=123).unroot()
    # tree.set_node_data('dist', {'e': 5, 'Y': 3}, inplace=True)
    # tree.write("/tmp/test1.tree")
    # c1, a, m = tree.draw(ts='p', layout='r', node_hover=True)
    # rtree, stats = root_on_minimal_ancestor_deviation(tree, return_stats=True)
    # c2, a, m = rtree.draw(ts='p', layout='r', node_hover=True)
    # print(stats)
    # print(rtree.get_node_data())
    # toytree.utils.show([c1, c2])

    # test1 alt-rooting rtree 5-tips variable edgelens
    # tree = toytree.rtree.random_topology(5, seed=123).unroot()
    # tree.set_node_data('dist', {'e': 5, 'Y': 3}, inplace=True)
    # tree.write("/tmp/test1.tree")
    # c1, a, m = tree.draw(ts='p', layout='r', node_hover=True)
    # rtree, stats = root_on_minimal_ancestor_deviation(tree, 'a', return_stats=True)
    # c2, a, m = rtree.draw(ts='p', layout='r', node_hover=True)
    # print(stats)
    # print(rtree.get_node_data())
    # toytree.utils.show([c1, c2])

    # test2
    # tree = toytree.rtree.random_topology(5, seed=123).unroot()
    # tree.set_node_data('dist', {'e': 5, 'Y': 3, 'X': 10}, inplace=True)
    # tree.write("/tmp/test2.tree")
    # c1, a, m = tree.draw(ts='p', layout='r', node_hover=True)
    # rtree, stats = root_on_minimal_ancestor_deviation(tree, return_stats=True)
    # c2, a, m = rtree.draw(ts='p', layout='r', node_hover=True)
    # print(stats)
    # print(rtree.get_node_data())
    # toytree.utils.show([c1, c2])

    # test w/ polytomies
    # tree = toytree.rtree.random_topology(10, seed=123).unroot()
    # tree.mod.collapse_nodes(1, 2, 12, 15, inplace=True)
    # tree.set_node_data('dist', {2: 5, 12: 3, 13: 10}, inplace=True)
    # tree.write("/tmp/test3.tree")
    # c1, a, m = tree.draw(ts='p', layout='r', node_hover=True)

    # tree = tree.mod.resolve_polytomies()
    # rtree, stats = root_on_minimal_ancestor_deviation(tree, return_stats=True)
    # c2, a, m = rtree.draw(ts='p', layout='r', node_hover=True)
    # print(stats)
    # print(rtree.get_node_data())
    # toytree.utils.show([c1, c2])
