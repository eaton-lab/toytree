"""Shared contracts for ordered categories generated from Brownian liabilities."""

import numpy as np

from toytree.core import Node
from toytree.pcm.src._shared.validation import (
    validate_feature_name,
    validate_positive_int,
    validate_state_labels,
)
from toytree.utils import ToytreeError


def cutpoints(values, *, nstates=None, standardized=False):
    """Validate finite ordered cutpoints, optionally in the inference convention."""
    try:
        objects = np.asarray(values, dtype=object)
        if any(isinstance(v, (bool, np.bool_)) for v in objects.flat):
            raise ValueError
        raw = np.asarray(values)
        if raw.dtype.kind not in "iuf" or raw.ndim != 1:
            raise ValueError
        cuts = raw.astype(float)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ToytreeError(
            "thresholds must be a one-dimensional real numeric sequence."
        ) from exc
    if not cuts.size or not np.isfinite(cuts).all() or np.any(cuts[1:] <= cuts[:-1]):
        raise ToytreeError(
            "thresholds must be finite and strictly increasing, "
            "with at least one cutpoint."
        )
    if nstates is not None and len(cuts) != nstates - 1:
        raise ToytreeError("thresholds must contain nstates - 1 cutpoints.")
    if standardized and cuts[0] != 0.0:
        raise ToytreeError(
            "Inference fixes diffusion to one and the first threshold to zero; "
            "transform liabilities, cutpoints and root priors into that convention."
        )
    return cuts.copy()


def ordered_labels(nstates, state_labels):
    """Use explicit supplied order, or the declared integer order 0..K-1."""
    nstates = validate_positive_int(nstates, "nstates")
    if nstates < 2:
        raise ToytreeError("nstates must be at least two.")
    if state_labels is None:
        return tuple(range(nstates))
    if isinstance(state_labels, (str, bytes)):
        raise ToytreeError(
            "state_labels must be a sequence of ordered labels, not a string."
        )
    try:
        return tuple(validate_state_labels(state_labels, nstates))
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "state_labels must be unique homogeneous integer or string labels."
        ) from exc


def resolve_ordered_labels(data, nstates, state_labels):
    """Resolve liability order without sorting observations or losing absent states.

    Unlike nominal CTMC states, reordering threshold categories changes the
    scientific model. Every explicit order must agree, including an ordered
    categorical dtype. An unordered dtype alone does not declare liability order.
    """
    import pandas as pd

    from toytree.data._src.metadata import metadata_from_data

    categorical = isinstance(getattr(data, "dtype", None), pd.CategoricalDtype)
    carried = metadata_from_data(data)
    attrs = getattr(data, "attrs", {})
    structured = "metadata" in attrs or getattr(data, "name", None) in attrs.get(
        "feature_metadata", {}
    )
    declarations = []
    if state_labels is not None:
        declarations.append(ordered_labels(nstates, state_labels))
    if carried and carried.get("type") == "probabilities":
        raise ToytreeError(
            "Threshold observations must be categories, not probabilities."
        )
    if carried and "state_labels" in carried and (structured or not categorical):
        declarations.append(ordered_labels(nstates, carried["state_labels"]))
    if categorical and data.cat.ordered:
        declarations.append(ordered_labels(nstates, data.cat.categories))
    elif categorical and not declarations:
        raise ToytreeError(
            "Unordered categorical data require state_labels or feature metadata "
            "to declare increasing liability order."
        )
    if declarations:
        if any(labels != declarations[0] for labels in declarations[1:]):
            raise ToytreeError(
                "Conflicting declared state order for threshold categories."
            )
        return declarations[0]
    return ordered_labels(nstates, None)


def category_indices(liabilities, thresholds):
    """Map [lower, upper) intervals; a liability at a cut enters the higher state."""
    return np.searchsorted(thresholds, liabilities, side="right")


def simulation_feature_name(name):
    """Protect core attributes and methods when storing both simulated columns."""
    name = validate_feature_name(name)
    if name.startswith("_") or hasattr(Node, name) or name in {"name", "support"}:
        raise ToytreeError("name collides with a core or private node attribute.")
    return name


PRIOR_VERSION = "threshold-bm-v1"


def resolve_priors(priors, nstates):
    """Resolve proper root and independent log-gap priors without hidden bounds."""
    from collections.abc import Mapping

    from toytree.pcm.src._shared.validation import validate_finite_float

    if priors is None:
        priors = {}
    keys = {"root_mean", "root_sd", "log_gap_mean", "log_gap_sd"}
    if not isinstance(priors, Mapping) or set(priors) - keys:
        raise ToytreeError(
            "priors must map root_mean, root_sd, log_gap_mean or log_gap_sd."
        )
    mean = validate_finite_float(priors.get("root_mean", 0.0), "root_mean")
    sd = validate_finite_float(priors.get("root_sd", 2.0), "root_sd")
    if sd <= 0 or not np.isfinite(sd * sd) or sd * sd == 0:
        raise ToytreeError(
            "root_sd must have a positive finite representable variance; "
            "rescale liability units."
        )

    def vector(key, default, positive=False):
        raw = np.asarray(priors.get(key, default), dtype=object)
        if raw.ndim == 0:
            value = validate_finite_float(raw.item(), key)
            if positive and value <= 0:
                raise ToytreeError(f"{key} must be positive.")
            return tuple([value] * (nstates - 2))
        if raw.shape != (nstates - 2,):
            raise ToytreeError(
                f"{key} must be a scalar or one value per free threshold gap."
            )
        values = tuple(validate_finite_float(value, key) for value in raw)
        if positive and any(value <= 0 for value in values):
            raise ToytreeError(f"{key} must be positive.")
        return values

    return dict(
        root_mean=mean,
        root_sd=sd,
        log_gap_mean=vector("log_gap_mean", 0.0),
        log_gap_sd=vector("log_gap_sd", 1.0, True),
    )


def cuts_from_log_gaps(log_gaps):
    """Construct finite cutpoints, rejecting overflow or unresolved positive gaps."""
    with np.errstate(over="ignore", under="ignore"):
        cuts = np.r_[0.0, np.cumsum(np.exp(log_gaps))]
    if not np.isfinite(cuts).all() or np.any(cuts[1:] <= cuts[:-1]):
        raise ToytreeError(
            "Threshold gaps overflow or cannot be resolved in floating point; "
            "rescale liability units or revise the log-gap prior."
        )
    return cuts


class ThresholdTreeModel:
    """Positive-edge tree of unique liabilities, with exact zero-edge contractions."""

    def __init__(
        self,
        tree,
        data,
        nstates,
        state_labels=None,
        thresholds=None,
        root_state=None,
        priors=None,
    ):
        import hashlib
        import json
        from numbers import Integral

        import pandas as pd

        from toytree.pcm.src._shared._inference_utils import align_series, validate_tree
        from toytree.pcm.src._shared.validation import validate_finite_float
        from toytree.pcm.src.discrete._ctmc_fit import normalize_observed_states

        self.tree = validate_tree(tree)
        if isinstance(data, str):
            if data not in tree.features:
                raise ToytreeError(f"Unknown trait feature: {data!r}.")
            data = tree.get_node_data(data)
        if isinstance(data, pd.DataFrame):
            if data.shape[1] != 1:
                raise ToytreeError(
                    "Threshold inference requires exactly one ordered trait."
                )
            data = data.iloc[:, 0]
        # Resolve before alignment converts categorical dtypes to object.
        self.labels = resolve_ordered_labels(data, nstates, state_labels)
        self.nstates = len(self.labels)
        self.priors = resolve_priors(priors, self.nstates)
        self.root_fixed = (
            None
            if root_state is None
            else validate_finite_float(root_state, "root_state")
        )
        self.free_thresholds = thresholds is None and self.nstates > 2
        self.fixed_thresholds = (
            None
            if self.free_thresholds
            else cutpoints(
                [0.0] if thresholds is None else thresholds,
                nstates=self.nstates,
                standardized=True,
            )
        )
        series = align_series(tree, data)
        self.name = validate_feature_name("X" if series.name is None else series.name)
        lookup = {label: index for index, label in enumerate(self.labels)}
        states = np.full(tree.nnodes, -1, dtype=int)
        for node, raw in series.items():
            missing = pd.isna(raw)
            if not isinstance(missing, (bool, np.bool_)):
                raise ToytreeError("Observed categories must be scalar labels.")
            if missing:
                continue
            value = normalize_observed_states([raw])[0]
            if isinstance(value, (bool, np.bool_)) or not isinstance(
                value, (str, Integral)
            ):
                raise ToytreeError(
                    "Observed categories must be declared integer or string labels."
                )
            if value not in lookup:
                raise ToytreeError(
                    "Observed category is not in state_labels; "
                    "supply the intended order explicitly."
                )
            states[node] = lookup[value]
        self.node_states = states
        self.nobs = int(np.sum(states >= 0))

        representatives = np.arange(tree.nnodes)

        def find(index):
            while representatives[index] != index:
                representatives[index] = representatives[representatives[index]]
                index = representatives[index]
            return int(index)

        for node in tree[:-1]:
            if node.dist == 0:
                representatives[find(node.idx)] = find(node.up.idx)
        roots = [find(i) for i in range(tree.nnodes)]
        unique = sorted(set(roots))
        mapping = {value: index for index, value in enumerate(unique)}
        self.node_groups = np.array([mapping[value] for value in roots])
        self.ngroups = len(unique)
        self.root = int(self.node_groups[-1])
        self.observed = np.full(self.ngroups, -1, dtype=int)
        for node, state in enumerate(states):
            if state < 0:
                continue
            group = self.node_groups[node]
            if self.observed[group] >= 0 and self.observed[group] != state:
                raise ToytreeError(
                    "Zero-length edges connect incompatible observed categories."
                )
            self.observed[group] = state
        self.nobserved_groups = int(np.sum(self.observed >= 0))
        edges = [
            (self.node_groups[node.up.idx], self.node_groups[node.idx], node.dist)
            for node in tree.traverse("preorder")
            if node.up is not None and node.dist > 0
        ]
        self.edge_parent = np.array([e[0] for e in edges], dtype=int)
        self.edge_child = np.array([e[1] for e in edges], dtype=int)
        self.edge_time = np.array([e[2] for e in edges], dtype=float)
        self.parent = np.full(self.ngroups, -1, dtype=int)
        self.incoming_time = np.zeros(self.ngroups)
        self.children = [[] for _ in range(self.ngroups)]
        neighbors = [[] for _ in range(self.ngroups)]
        for parent, child, duration in edges:
            self.parent[child] = parent
            self.incoming_time[child] = duration
            self.children[parent].append(child)
            neighbors[parent].append((child, duration))
            neighbors[child].append((parent, duration))
        order, colors, stack = [], np.zeros(self.ngroups, dtype=int), [self.root]
        while stack:
            group = stack.pop()
            order.append(group)
            for child in self.children[group]:
                colors[child] = 1 - colors[group]
            stack.extend(reversed(self.children[group]))
        self.preorder = np.asarray(order)
        self.preorder_position = np.empty(self.ngroups, dtype=int)
        self.preorder_position[self.preorder] = np.arange(self.ngroups)
        self.subtree_size = np.ones(self.ngroups, dtype=int)
        for group in self.preorder[::-1]:
            if self.parent[group] >= 0:
                self.subtree_size[self.parent[group]] += self.subtree_size[group]
        active = np.ones(self.ngroups, dtype=bool)
        if self.root_fixed is not None:
            active[self.root] = False
        self.colors = [np.flatnonzero(active & (colors == color)) for color in range(2)]
        self.subtree_roots = np.array(
            [g for g in order if g != self.root and self.children[g]], dtype=int
        )

        row, column, weight = [], [], []
        self.total_weight = np.zeros(self.ngroups)
        self.prior_weight = np.zeros(self.ngroups)
        self.conditional_sd = np.zeros(self.ngroups)
        for group, adjacent in enumerate(neighbors):
            variances = [duration for _, duration in adjacent]
            prior_active = group == self.root and self.root_fixed is None
            if prior_active:
                variances.append(self.priors["root_sd"] ** 2)
            if not variances:
                continue
            scale = min(variances)
            for neighbor, duration in adjacent:
                row.append(group)
                column.append(neighbor)
                weight.append(scale / duration)
            total = sum(scale / duration for _, duration in adjacent)
            if prior_active:
                self.prior_weight[group] = scale / (self.priors["root_sd"] ** 2)
                total += self.prior_weight[group]
            self.total_weight[group] = total
            self.conditional_sd[group] = np.sqrt(scale) / np.sqrt(total)
        self.neighbor_row = np.asarray(row, dtype=int)
        self.neighbor_column = np.asarray(column, dtype=int)
        self.neighbor_weight = np.asarray(weight)
        if self.root_fixed is not None:
            self.conditional_sd[self.root] = 0.0
            state = self.observed[self.root]
            if state >= 0:
                if self.fixed_thresholds is not None:
                    possible = (
                        category_indices(self.root_fixed, self.fixed_thresholds)
                        == state
                    )
                else:
                    possible = (
                        self.root_fixed < 0
                        if state == 0
                        else self.root_fixed >= 0
                        if state == 1
                        else self.root_fixed > 0
                    )
                if not possible:
                    raise ToytreeError(
                        "Fixed root liability conflicts with its observed category "
                        "through zero-length edges."
                    )
        evidence = dict(
            tree=[
                (
                    node.idx,
                    None if node.up is None else node.up.idx,
                    node.dist,
                    node.name,
                )
                for node in tree
            ],
            states=states.tolist(),
            labels=self.labels,
            name=self.name,
            fixed_thresholds=None
            if self.fixed_thresholds is None
            else self.fixed_thresholds.tolist(),
            root_fixed=self.root_fixed,
            priors=self.priors,
            prior_version=PRIOR_VERSION,
        )
        self.fingerprint = hashlib.sha256(
            json.dumps(evidence, sort_keys=True).encode()
        ).hexdigest()

    def conditional_means(self, values):
        """Compute one-node Gaussian means with normalized local precisions."""
        result = np.bincount(
            self.neighbor_row,
            weights=self.neighbor_weight * values[self.neighbor_column],
            minlength=self.ngroups,
        ).astype(float, copy=False)
        result += self.prior_weight * self.priors["root_mean"]
        result = np.divide(
            result,
            self.total_weight,
            out=np.zeros_like(result),
            where=self.total_weight > 0,
        )
        if self.root_fixed is not None:
            result[self.root] = self.root_fixed
        return result

    def intervals(self, cuts):
        """Return [lower, upper) observation constraints for every unique liability."""
        bounds = np.r_[-np.inf, cuts, np.inf]
        lower, upper = np.full(self.ngroups, -np.inf), np.full(self.ngroups, np.inf)
        observed = self.observed >= 0
        lower[observed] = bounds[self.observed[observed]]
        upper[observed] = bounds[self.observed[observed] + 1]
        return lower, upper

    def subtree(self, group):
        """Return a view of descendant groups without storing all node-pair sets."""
        start = self.preorder_position[group]
        return self.preorder[start : start + self.subtree_size[group]]

    def joint_log_density(self, values, log_gaps):
        """Joint latent density in liability/log-gap coordinates, not observed LL."""
        cuts = (
            cuts_from_log_gaps(log_gaps)
            if self.free_thresholds
            else self.fixed_thresholds
        )
        lower, upper = self.intervals(cuts)
        if np.any(values < lower) or np.any(values >= upper):
            return -np.inf
        if self.root_fixed is not None and values[self.root] != self.root_fixed:
            return -np.inf
        z = (values[self.edge_child] - values[self.edge_parent]) / np.sqrt(
            self.edge_time
        )
        value = -0.5 * np.sum((np.log(2 * np.pi) + np.log(self.edge_time)) + z * z)
        if self.root_fixed is None:
            sd = self.priors["root_sd"]
            z = (values[self.root] - self.priors["root_mean"]) / sd
            value += -0.5 * (np.log(2 * np.pi) + 2 * np.log(sd) + z * z)
        if self.free_thresholds:
            sd = np.asarray(self.priors["log_gap_sd"])
            z = (log_gaps - np.asarray(self.priors["log_gap_mean"])) / sd
            value += -0.5 * np.sum(np.log(2 * np.pi) + 2 * np.log(sd) + z * z)
        return float(value)
