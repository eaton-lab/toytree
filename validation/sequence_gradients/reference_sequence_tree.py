"""Scaled pruning and fixed-topology sequence likelihood fitting."""

import warnings
from copy import deepcopy

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from toytree import ToyTree
from toytree.utils import ToytreeError

from ._edge_groups import edge_groups
from ._gradient_reference_parameters import ModelCoordinates, joint_fit, numerical_score
from .nucleotide_model import NucleotideModel
from .sequence_distance import _alignment
from .sequence_likelihood import _INDICATORS

__all__ = ["sequence_tree_loglikelihood", "fit_sequence_tree"]


def _validate_tree_model(tree, model):
    """Validate tree connectivity, labels, lengths, and the fixed model."""
    if not isinstance(tree, ToyTree):
        raise ToytreeError("tree must be a ToyTree.")
    model = NucleotideModel() if model is None else model
    if not isinstance(model, NucleotideModel):
        raise ToytreeError("model must be a NucleotideModel instance or None (JC69).")
    names = tree.get_tip_labels()
    if any(not isinstance(n, str) or not n.strip() for n in names) or len(
        set(names)
    ) != len(names):
        raise ToytreeError("Tree tips require unique, nonempty string names.")
    nodes = list(tree)
    if [n.idx for n in nodes] != list(range(len(nodes))) or nodes[
        -1
    ] is not tree.treenode:
        raise ToytreeError("Tree indexing is inconsistent.")
    if any(not np.isfinite(n.dist) or n.dist < 0 for n in nodes):
        raise ToytreeError(
            "All stored lengths must be finite and nonnegative, including the stem."
        )
    for node in nodes:
        if node is tree.treenode:
            if node.up is not None:
                raise ToytreeError("Root has a parent.")
        elif node.up is None or node not in node.up.children:
            raise ToytreeError("Tree parent-child links are inconsistent.")
        if any(
            c.up is not node
            or c.idx is None
            or c.idx < 0
            or c.idx >= node.idx
            or nodes[c.idx] is not c
            for c in node.children
        ):
            raise ToytreeError(
                "Tree child links or postorder indices are inconsistent."
            )
    return model


def _normalized(values):
    """Rescale each site's partials without replacing impossible observations."""
    scale = values.max(axis=1)
    safe = np.where(scale > 0, scale, 1.0)
    return values / safe[:, None], scale


class _SequencePruning:
    """Compiled tree/alignment context with compressed original-order patterns."""

    def __init__(self, tree, alignment, model, ambiguity):
        self.model = _validate_tree_model(tree, model)
        if ambiguity not in ("likelihood", "missing"):
            raise ToytreeError("ambiguity must be 'likelihood' or 'missing'.")
        codes, labels = _alignment(
            alignment,
            "fractional" if ambiguity == "likelihood" else "missing",
            minimum=1,
        )
        if set(labels) != set(tree.get_tip_labels()):
            raise ToytreeError("Alignment labels must exactly match tree tips.")
        order = [labels.index(n.name) for n in tree[: tree.ntips]]
        codes = codes[order]
        self.n_observed = (codes >= 0).sum(axis=0)
        self.patterns, self.inverse, self.counts = np.unique(
            codes.T, axis=0, return_inverse=True, return_counts=True
        )
        self.nodes = list(tree)
        self.children = [tuple(c.idx for c in n.children) for n in tree]
        self.ntips, self.nsites = tree.ntips, codes.shape[1]
        self.tip_observed = (codes >= 0).sum(axis=1)
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        self.unknown = (self.patterns < 0).all(axis=1)
        self._partials = np.empty((len(self.nodes), len(self.counts), 4))
        # Leaf indicators are constant: store them once in the working buffer.
        for idx in range(tree.ntips):
            self._partials[idx] = indicators[self.patterns[:, idx]]
        self._logscale = np.zeros((len(self.nodes), len(self.counts)))
        self._contributions = None
        self.evaluations = 0

    def _transitions(self, lengths):
        """Batch spectral transitions, retaining the public precision checks."""
        model = self.model
        distances, inverse = np.unique(lengths[:-1], return_inverse=True)
        with np.errstate(over="ignore"):
            decay = np.exp(distances[:, None] * model._eigenvalues)
        vectors = model._eigenvectors
        matrices = (vectors[None, :, :] * decay[:, None, :]) @ vectors.T
        matrices *= np.sqrt(model._pi[None, :] / model._pi[:, None])
        matrices[distances == 0] = np.eye(4)
        if (
            not np.isfinite(matrices).all()
            or matrices.min(initial=0) < -1e-10
            or not np.allclose(matrices.sum(axis=2), 1, atol=1e-10)
        ):
            raise ToytreeError("Transition probabilities lost numerical precision.")
        np.maximum(matrices, 0, out=matrices)
        matrices /= matrices.sum(axis=2)[:, :, None]
        return matrices[inverse]

    def evaluate(self, lengths, gradient=False):
        """Return pattern log-likelihoods and optional incoming-edge scores."""
        n = len(self.nodes)
        m = len(self.counts)
        self.evaluations += 1
        partials = self._partials
        logscale = self._logscale
        logscale.fill(0)
        transitions = self._transitions(lengths)
        if gradient and self._contributions is None:
            self._contributions = np.empty_like(partials)
        contributions = self._contributions if gradient else None
        for idx, children in enumerate(self.children):
            if not children:
                continue
            current = np.ones((m, 4))
            for child in children:
                p = transitions[child]
                contribution = partials[child] @ p.T
                if gradient:
                    contributions[child] = contribution
                current, scale = _normalized(current * contribution)
                with np.errstate(divide="ignore"):
                    logscale[idx] += logscale[child] + np.log(scale)
            partials[idx] = current
        rootprob = partials[-1] @ self.model._pi
        with np.errstate(divide="ignore"):
            site = logscale[-1] + np.log(rootprob)
        # Fully unknown columns integrate to exactly one.
        unknown = self.unknown
        site[unknown] = 0.0
        if not gradient or not np.isfinite(site).all():
            return site, None
        outside = [None] * n
        outside[-1] = np.broadcast_to(self.model._pi, (m, 4))
        scores = np.zeros(n)
        for parent in range(n - 1, -1, -1):
            children = self.children[parent]
            if not children:
                continue
            prefix = [np.ones((m, 4))]
            for child in children:
                prefix.append(_normalized(prefix[-1] * contributions[child])[0])
            suffix = np.ones((m, 4))
            for position in range(len(children) - 1, -1, -1):
                child = children[position]
                context = _normalized(outside[parent] * prefix[position] * suffix)[0]
                denominator = np.sum(context * contributions[child], axis=1)
                derivative = partials[child] @ (self.model._q @ transitions[child]).T
                score = np.sum(context * derivative, axis=1) / denominator
                score[unknown] = 0.0
                scores[child] = self.counts @ score
                outside[child] = _normalized(context @ transitions[child])[0]
                suffix = _normalized(suffix * contributions[child])[0]
        return site, scores


def sequence_tree_loglikelihood(
    tree, alignment, *, model=None, ambiguity="likelihood", full=False
):
    """Evaluate a fixed tree and aligned DNA under a stationary reversible model.

    model is a NucleotideModel instance; None selects JC69. Frequencies and
    exchangeabilities are fixed. Alignment types follow sequence_distance_matrix,
    with exact unique tip-label matching, and singleton trees are supported.
    Patterns are compressed and partial likelihoods scaled after each child.
    Inputs, tree indexing and node features are unchanged.

    Partial IUPAC states use compatible-state likelihood sums by default;
    ambiguity='missing' instead treats them as unknown. N, gaps, ?, and . are
    unknown states (four ones), not extra states or deletion events. No columns
    are discarded. Fully unknown columns have log-likelihood zero. An impossible
    observed pattern (e.g. conflicting tips across only zero edges) has -inf.
    The root prior is the stationary frequency vector. A stored root stem is
    ignored; moving the drawing root cannot change a reversible likelihood.

    Return a scalar log-likelihood. full=True returns log_likelihood,
    site_log_likelihoods (Series, original zero-based column order), patterns
    (counts and log-likelihoods), site_pattern_indices, n_sites, n_patterns,
    n_observed_tips (per site), model, base_frequencies, exchangeabilities,
    ambiguity, and ignored_root_stem.

    This is a substitution-only score for an already aligned set of homologous
    sites. It is not an indel model or a normalized probability over alternative
    alignments. Different masking or gap placement changes which observations
    are scored; raw likelihoods alone must not select alignment methods.
    """
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    context = _SequencePruning(tree, alignment, model, ambiguity)
    site, _ = context.evaluate(np.array([n.dist for n in tree]))
    total = float(context.counts @ site)
    if not full:
        return total
    return dict(
        log_likelihood=total,
        site_log_likelihoods=pd.Series(site[context.inverse], name="log_likelihood"),
        patterns=pd.DataFrame({"count": context.counts, "log_likelihood": site}),
        site_pattern_indices=context.inverse.copy(),
        n_sites=context.nsites,
        n_patterns=len(site),
        n_observed_tips=pd.Series(context.n_observed, name="n_observed_tips"),
        model=context.model.name,
        base_frequencies=context.model.base_frequencies,
        exchangeabilities=context.model.exchangeabilities,
        ambiguity=ambiguity,
        ignored_root_stem=tree.treenode.dist,
    )


def fit_sequence_tree(
    tree,
    alignment,
    *,
    model=None,
    ambiguity="likelihood",
    max_length=10.0,
    fit_parameters=(),
    kappa_bounds=(1e-3, 1e3),
    min_frequency=1e-6,
    max_iter=500,
    tol=1e-6,
    full=False,
):
    """Fit nonnegative branch lengths on a fixed topology using sequence likelihood.

    Model, alignment and ambiguity semantics match sequence_tree_loglikelihood.
    At least two tips and some jointly observed sites are needed; tips with no
    usable observations are rejected. By default only lengths are fitted.
    fit_parameters can select "kappa" for K80 or "kappa" and/or
    "base_frequencies" for HKY85. Unselected parameters stay fixed.
    kappa_bounds constrains estimated kappa; min_frequency constrains estimated
    frequencies. Starting values must already satisfy these numerical constraints
    (frequencies strictly exceed the floor); they are not priors. Model gradients
    are numerical, checked with a separate step. Two deterministic model starts
    (supplied and neutral) are tried; the best verified solution is returned.
    Negative input lengths are rejected; nonnegative distance refitting can
    initialize a NJ/BIONJ tree that has negative estimates.

    Each identifiable unrooted split has one fitted length. Binary-root halves
    and serial unary edges share its sum, allocated proportional to starting
    lengths (equally if all zero). Root stems and incoming edges above all tips
    remain unchanged. Topology, child order, names, features and indices are
    preserved in an independently owned tree; zero edges are not contracted.

    max_length is the positive upper bound on each fitted split sum, default 10;
    initial sums above it raise. L-BFGS-B uses analytical pruning gradients,
    with a checked SLSQP fallback for a stalled line search. Separate finite
    differences and feasible local perturbations verify the solution.
    tol (default 1e-6) applies per alignment site; max_iter limits each solver
    stage's iterations. A failed solver/optimality check raises. Numerical-flat fits are
    rejected. Upper-bound or locally flat edge groups warn and are reported;
    zero optima are valid. No global optimum or confidence interval is promised.

    Return a copied ToyTree, or with full=True a dictionary with tree,
    log_likelihood, initial_log_likelihood, site_log_likelihoods, solver, and
    edges, fitted_model and parameters. The latter table records initial/fitted
    values, estimated flags, numerical bounds and boundary/flatness flags.
    Edge rows report grouped sums, allocation, original/fitted lengths,
    whether fitted, and zero/upper-bound/locally-flat status. Arbitrary root and
    unary allocations do not become identifiable through sequence fitting.
    """
    if not isinstance(full, (bool, np.bool_)):
        raise ToytreeError("full must be a boolean.")
    for value, name in [(max_length, "max_length"), (tol, "tol")]:
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, (int, float, np.integer, np.floating))
            or not np.isfinite(value)
            or value <= 0
        ):
            raise ToytreeError(f"{name} must be a finite positive number.")
    if (
        isinstance(max_iter, (bool, np.bool_))
        or not isinstance(max_iter, (int, np.integer))
        or max_iter < 1
    ):
        raise ToytreeError("max_iter must be a positive integer.")
    context = _SequencePruning(tree, alignment, model, ambiguity)
    if (
        tree.ntips < 2
        or (context.tip_observed == 0).any()
        or not (context.n_observed >= 2).any()
    ):
        raise ToytreeError(
            "Fitting requires at least two tips, observations at every tip, "
            "and jointly observed sites."
        )
    coordinates = ModelCoordinates(
        context.model, fit_parameters, kappa_bounds, min_frequency
    )
    groups, unfitted = edge_groups(tree, tree.get_tip_labels())
    lengths = np.array([n.dist for n in tree])
    starts = np.array([sum(lengths[indices]) for _, indices in groups])
    if not np.isfinite(starts).all() or (starts > max_length).any():
        raise ToytreeError(
            "Initial split sums exceed max_length; increase the bound explicitly."
        )
    shares = []
    for (_, indices), total in zip(groups, starts):
        shares.append(
            lengths[indices] / total
            if total
            else np.full(len(indices), 1 / len(indices))
        )

    ngroups = len(groups)
    bounds = [(0.0, float(max_length))] * ngroups + coordinates.bounds
    starts = np.concatenate([starts, coordinates.starts])

    def expand(values):
        result = lengths.copy()
        for value, (_, indices), fraction in zip(values, groups, shares):
            result[indices] = value * fraction
        return result

    def objective(values, jac=True):
        context.model = coordinates.decode(values[ngroups:])
        site, score = context.evaluate(expand(values), gradient=jac)
        value = -float(context.counts @ site) / context.nsites
        if not jac:
            return value
        if score is None:
            return value, np.zeros(len(values))
        gradient = np.array(
            [
                -np.dot(score[indices], fraction) / context.nsites
                for (_, indices), fraction in zip(groups, shares)
            ]
        )
        if coordinates.selected:
            parameter_gradient = [
                numerical_score(objective, values, i, bounds)
                for i in range(ngroups, len(values))
            ]
            context.model = coordinates.decode(values[ngroups:])
            gradient = np.concatenate([gradient, parameter_gradient])
        return value, gradient

    initial = objective(starts, False)
    # Use an interior start when zero edges make the input likelihood impossible.
    start = (
        starts.copy()
        if np.isfinite(initial)
        else np.concatenate(
            [np.maximum(starts[:ngroups], min(0.1, max_length / 2)), coordinates.starts]
        )
    )
    probes = [
        objective(
            np.concatenate([np.full(ngroups, min(t, max_length)), coordinates.starts]),
            False,
        )
        for t in (
            min(1.0, max_length) * 0.01,
            min(1.0, max_length) * 0.1,
            min(1.0, max_length),
        )
    ]
    if np.isfinite(probes).all() and np.ptp(probes) < 1e-10:
        raise ToytreeError(
            "The sequence likelihood is numerically flat; lengths are not identifiable."
        )
    check = max(1e-5, tol * 10)
    failed_starts = []
    if coordinates.selected:
        neutral = np.concatenate([start[:ngroups], coordinates.neutral])
        candidates = [start]
        if not np.array_equal(start, neutral):
            candidates.append(neutral)
        fit, method, flat, violation, iterations, evaluations, failed_starts = (
            joint_fit(objective, candidates, bounds, initial, ngroups, max_iter, tol)
        )
        values = fit.x
    else:
        fit = minimize(
            objective,
            start,
            method="L-BFGS-B",
            jac=True,
            bounds=[(0.0, float(max_length))] * len(groups),
            options={
                "maxiter": int(max_iter),
                "gtol": tol * 0.1,
                "ftol": 1e-14,
                "maxls": 50,
            },
        )
        method = "L-BFGS-B"
        iterations, evaluations = int(fit.nit), int(fit.nfev)
        # An impossible zero-edge trial can stop L-BFGS-B's line search at the
        # starting point despite a large score. SLSQP uses a different line search;
        # both results must pass the same independent checks below.
        projected_start = np.asarray(fit.jac).copy()
        projected_start[(fit.x <= 1e-8) & (projected_start > 0)] = 0
        projected_start[(fit.x >= max_length - 1e-8) & (projected_start < 0)] = 0
        if (
            fit.success
            and np.isfinite(fit.fun)
            and np.max(np.abs(projected_start)) > max(1e-5, tol * 10)
        ):
            fit = minimize(
                objective,
                fit.x,
                method="SLSQP",
                jac=True,
                bounds=[(0.0, float(max_length))] * len(groups),
                options={"maxiter": int(max_iter), "ftol": 1e-14},
            )
            method = "SLSQP (after L-BFGS-B)"
            iterations += int(fit.nit)
            evaluations += int(fit.nfev)
        if not fit.success or not np.isfinite(fit.fun):
            raise ToytreeError(
                f"Sequence branch fitting did not converge: {fit.message}"
            )
        values = fit.x
        value, gradient = objective(values)
        if not np.isfinite(gradient).all():
            raise ToytreeError(
                "Sequence fitting produced nonfinite likelihood derivatives."
            )
        finite_gradient, flat = [], []
        improvement = 0.0
        for i, x in enumerate(values):
            h = max(1e-6, abs(x) * 1e-4)
            lo, hi = max(0.0, x - h), min(max_length, x + h)
            a, b = values.copy(), values.copy()
            a[i], b[i] = lo, hi
            fa, fb = objective(a, False), objective(b, False)
            finite_gradient.append((fb - fa) / (hi - lo))
            improvement = max(improvement, value - min(fa, fb))
            hflat = min(max_length / 4, max(0.01, abs(x) * 0.1))
            a[i], b[i] = max(0.0, x - hflat), min(max_length, x + hflat)
            flat.append(
                abs(objective(a, False) - value) < 1e-12
                and abs(objective(b, False) - value) < 1e-12
            )
        # At exact zero use the analytical one-sided score; numerical secants at
        # boundaries carry O(h) error, so only interior derivative agreement is used.
        interior = (values > 1e-5) & (values < max_length - 1e-5)
        check = max(1e-5, tol * 10)
        if (
            interior.any()
            and np.max(np.abs(np.array(finite_gradient)[interior] - gradient[interior]))
            > check
        ):
            raise ToytreeError(
                "Sequence fitting failed independent gradient verification."
            )
        projected = gradient.copy()
        projected[(values <= 1e-8) & (gradient > 0)] = 0
        projected[(values >= max_length - 1e-8) & (gradient < 0)] = 0
        violation = float(np.max(np.abs(projected)))
        if violation > check or improvement > 1e-9 or value > initial + 1e-9:
            raise ToytreeError(
                "Sequence fitting failed the independent optimality check."
            )
        if all(flat):
            raise ToytreeError(
                "The fitted likelihood is numerically flat in all lengths."
            )
    context.model = coordinates.decode(values[ngroups:])
    parameter_table = coordinates.table(context.model, flat[ngroups:])
    if parameter_table.at_bound.any() or parameter_table.locally_flat.any():
        warnings.warn(
            "Sequence fit contains boundary or locally flat model parameters; "
            "inspect full=True diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    result = tree.copy()
    fitted = expand(values)
    records = []
    for group, ((_, indices), fraction) in enumerate(zip(groups, shares)):
        for idx, allocation in zip(indices, fraction):
            result[idx]._dist = float(fitted[idx])
            records.append(
                dict(
                    node_idx=idx,
                    group=group,
                    fitted=True,
                    allocation=allocation,
                    original_length=lengths[idx],
                    fitted_length=fitted[idx],
                    group_length=values[group],
                    zero_bound=values[group] <= 1e-8,
                    upper_bound=values[group] >= max_length - 1e-8,
                    locally_flat=flat[group],
                )
            )
    for idx in unfitted:
        records.append(
            dict(
                node_idx=idx,
                group=None,
                fitted=False,
                allocation=np.nan,
                original_length=lengths[idx],
                fitted_length=lengths[idx],
                group_length=np.nan,
                zero_bound=False,
                upper_bound=False,
                locally_flat=False,
            )
        )
    result._update()
    table = pd.DataFrame(records).set_index("node_idx").sort_index()
    table["group"] = table["group"].astype("Int64")
    if table.upper_bound.any() or table.locally_flat.any():
        warnings.warn(
            "Sequence fit contains upper-bound or locally flat edge groups; "
            "inspect full=True diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    site, _ = context.evaluate(fitted)
    output = dict(
        tree=result,
        model=context.model.name,
        fitted_model=deepcopy(context.model),
        parameters=parameter_table,
        base_frequencies=context.model.base_frequencies,
        exchangeabilities=context.model.exchangeabilities,
        ambiguity=ambiguity,
        log_likelihood=float(context.counts @ site),
        initial_log_likelihood=-initial * context.nsites,
        site_log_likelihoods=pd.Series(site[context.inverse], name="log_likelihood"),
        edges=table,
        solver=dict(
            success=True,
            method=method,
            iterations=iterations,
            evaluations=evaluations,
            total_likelihood_evaluations=context.evaluations,
            failed_starts=failed_starts,
            attempted_starts=len(candidates) if coordinates.selected else 1,
            projected_gradient=violation,
            optimality_tolerance=check,
            max_length=float(max_length),
            message=str(fit.message),
        ),
    )
    return output if full else result
