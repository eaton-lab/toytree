"""Scaled pruning and fixed-topology sequence likelihood fitting."""

import warnings
from copy import deepcopy

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp

from toytree import ToyTree
from toytree.infer.src._shared._edge_groups import edge_groups
from toytree.infer.src._shared._prepared_alignment import pruning_data
from toytree.infer.src._shared._sequence_search_config import setting
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.distance.sequence_likelihood import _INDICATORS
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src.likelihood._sequence_parameters import (
    ModelCoordinates,
    joint_fit,
)
from toytree.infer.src.likelihood._sequence_pruning_backend import workspace
from toytree.infer.src.models.nucleotide_model import NucleotideModel
from toytree.infer.src.models.site_rates import (
    SiteRateMixture,
    _scaled_lengths,
    _validate_mixture,
)
from toytree.utils import ToytreeError

__all__ = ["sequence_tree_loglikelihood", "fit_sequence_tree"]

# Temporary forward states are local to one evaluation, never keyed across fits.
_FORWARD_CACHE_BYTES = 32 * 1024**2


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
    """Rescale four DNA states, retaining zeros and nonfinite propagation.

    Column-wise ufuncs avoid the strided four-element reduction per pattern.
    They select the same maximum without changing normalization arithmetic.
    """
    scale = np.maximum(
        np.maximum(values[:, 0], values[:, 1]),
        np.maximum(values[:, 2], values[:, 3]),
    )
    safe = np.where(scale > 0, scale, 1.0)
    return values / safe[:, None], scale


def _sum_states(values):
    """Sum four contiguous states in the same order as the short NumPy reduction."""
    return ((values[:, 0] + values[:, 1]) + values[:, 2]) + values[:, 3]


def _single_edge_indices(groups):
    """Identify the one-to-one split mapping without reallocating per probe."""
    if all(len(indices) == 1 for _, indices in groups):
        return np.array([indices[0] for _, indices in groups], dtype=np.intp)
    return None


class _SequencePruning:
    """Compiled tree/alignment context with compressed original-order patterns."""

    def __init__(self, tree, alignment, model, ambiguity, rate_mixture=None):
        self.rate_mixture = _validate_mixture(rate_mixture)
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
        (
            self.patterns,
            self.inverse,
            self.counts,
            self.n_observed,
            self.tip_observed,
        ) = pruning_data(alignment, codes, labels, tree.get_tip_labels())
        self.nodes = list(tree)
        self.children = [tuple(c.idx for c in n.children) for n in tree]
        self.ntips, self.nsites = tree.ntips, codes.shape[1]
        indicators = np.vstack([_INDICATORS, np.ones(4)])
        self.unknown = (self.patterns < 0).all(axis=1)
        self._partials = np.empty((len(self.nodes), len(self.counts), 4))
        # Leaf indicators are constant: store them once in the working buffer.
        for idx in range(tree.ntips):
            self._partials[idx] = indicators[self.patterns[:, idx]]
        self._logscale = np.zeros((len(self.nodes), len(self.counts)))
        self._contributions = None
        self.evaluations = 0
        self._workspace = workspace(self)

    def _transitions(self, lengths):
        """Batch spectral transitions, retaining the public precision checks."""
        model = self.model
        if self._workspace is not None:
            return self._workspace.transitions(model, lengths)
        distances, inverse = np.unique(lengths[:-1], return_inverse=True)
        with np.errstate(over="ignore"):
            arguments = distances[:, None] * model._eigenvalues
            decay = np.exp(arguments)
            short = distances * abs(model._eigenvalues[0]) <= 0.1
            decay[short] = np.expm1(arguments[short])
        vectors = model._eigenvectors
        matrices = (vectors[None, :, :] * decay[:, None, :]) @ vectors.T
        matrices *= np.sqrt(model._pi[None, :] / model._pi[:, None])
        matrices[short] += np.eye(4)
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

    def _transition_derivatives(self, lengths, dq):
        """Spectral Frechet derivatives, stable at repeated eigenvalues.

        Divided differences use the larger exponent and expm1; no eigenvector
        derivatives or division by a vanishing eigenvalue gap are required.
        """
        model = self.model
        values, vectors = model._eigenvalues, model._eigenvectors
        rootpi = np.sqrt(model._pi)
        transformed = (
            vectors.T @ (rootpi[None, :, None] * dq / rootpi[None, None, :]) @ vectors
        )
        # The stationary eigenvalue is identically zero for every valid Q.
        # Enforce its exact derivative rather than amplifying roundoff at long t.
        transformed[:, -1, -1] = 0
        distances, inverse = np.unique(lengths[:-1], return_inverse=True)
        gap = np.abs(values[:, None] - values[None, :])
        high = np.maximum(values[:, None], values[None, :])
        with np.errstate(over="ignore", invalid="ignore"):
            z = distances[:, None, None] * gap
            divided = np.broadcast_to(distances[:, None, None], z.shape).copy()
            np.divide(-np.expm1(-z), gap, out=divided, where=gap != 0)
            divided *= np.exp(distances[:, None, None] * high)
        # No model effect on an exactly zero-length transition.
        divided[distances == 0] = 0
        result = vectors @ (divided[:, None] * transformed[None]) @ vectors.T
        result *= rootpi[None, :] / rootpi[:, None]
        return result[inverse]

    def evaluate(
        self, lengths, gradient=False, model_derivatives=None, rate_derivatives=None
    ):
        """Marginalize a single site category over the entire tree."""
        mixture = self.rate_mixture
        if gradient and self._workspace is not None and len(mixture.rates) > 1:
            from toytree.infer.src.likelihood._sequence_mixture_workspace import (
                can_allocate,
                evaluate,
            )

            if can_allocate(self, len(mixture.rates)):
                return evaluate(self, lengths, model_derivatives, rate_derivatives)
        if mixture.rates == (1.0,):
            return self._evaluate_category(lengths, gradient, model_derivatives)
        # Posterior category weights need all likelihoods before scoring. Keep
        # forward states only when their total storage fits the private cap;
        # larger alignments retain the original two-pass calculation.
        category_bytes = (
            2 * self._partials.nbytes
            + (len(lengths) - 1) * 16 * 8
            + 2 * len(self.counts) * 8
        )
        cache = (
            []
            if gradient and category_bytes * len(mixture.rates) <= _FORWARD_CACHE_BYTES
            else None
        )
        logs = np.array(
            [
                self._evaluate_category(_scaled_lengths(lengths, rate), capture=cache)[
                    0
                ]
                for rate in mixture.rates
            ]
        )
        joint = logs + np.log(mixture.weights)[:, None]
        site = logsumexp(joint, axis=0)
        site[self.unknown] = 0
        self.model_scores = None
        if not gradient or not np.isfinite(site).all():
            return site, None
        posterior = np.exp(joint - site[None, :])
        scores = np.zeros(len(lengths))
        model_scores = (
            None if model_derivatives is None else np.zeros(len(model_derivatives[0]))
        )
        self.alpha_score = 0.0
        for category, (rate, responsibility) in enumerate(
            zip(mixture.rates, posterior)
        ):
            _, edge_score = self._evaluate_category(
                _scaled_lengths(lengths, rate),
                True,
                model_derivatives,
                pattern_weights=self.counts * responsibility,
                forward=None if cache is None else cache[category],
            )
            if cache is not None:
                cache[category] = None
            scores += rate * edge_score
            if rate_derivatives is not None:
                self.alpha_score += rate_derivatives[category] * (
                    lengths[:-1] @ edge_score[:-1]
                )
            if model_scores is not None:
                model_scores += self.model_scores
        self.model_scores = model_scores
        return site, scores

    def _evaluate_category(
        self,
        lengths,
        gradient=False,
        model_derivatives=None,
        pattern_weights=None,
        forward=None,
        capture=None,
    ):
        """Return pattern log-likelihoods and optional incoming-edge scores."""
        if self._workspace is not None:
            return self._workspace.evaluate(
                self,
                lengths,
                gradient,
                model_derivatives,
                pattern_weights,
                forward,
                capture,
            )
        n = len(self.nodes)
        m = len(self.counts)
        self.evaluations += 1
        if forward is None:
            partials = self._partials
            logscale = self._logscale
            logscale.fill(0)
            transitions = self._transitions(lengths)
            if (gradient or capture is not None) and self._contributions is None:
                self._contributions = np.empty_like(partials)
            contributions = (
                self._contributions if gradient or capture is not None else None
            )
            for idx, children in enumerate(self.children):
                if not children:
                    continue
                current = np.ones((m, 4))
                for child in children:
                    p = transitions[child]
                    contribution = partials[child] @ p.T
                    if contributions is not None:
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
            if capture is not None:
                capture.append(
                    (partials.copy(), contributions.copy(), transitions, rootprob, site)
                )
        else:
            partials, contributions, transitions, rootprob, site = forward
        unknown = self.unknown
        if not gradient or (pattern_weights is None and not np.isfinite(site).all()):
            return site, None
        counts = self.counts if pattern_weights is None else pattern_weights
        active = (counts > 0) & ~unknown
        outside = [None] * n
        outside[-1] = np.broadcast_to(self.model._pi, (m, 4))
        scores = np.zeros(n)
        self.model_scores = None
        if model_derivatives is not None:
            dq, dpi = model_derivatives
            transition_derivatives = self._transition_derivatives(lengths, dq)
            root_score = np.zeros((m, len(dpi)))
            np.divide(
                partials[-1] @ dpi.T,
                rootprob[:, None],
                out=root_score,
                where=active[:, None],
            )
            self.model_scores = counts @ root_score
        for parent in range(n - 1, -1, -1):
            children = self.children[parent]
            if not children:
                continue
            prefix = [np.ones((m, 4))]
            for child in children[:-1]:
                prefix.append(_normalized(prefix[-1] * contributions[child])[0])
            suffix = np.ones((m, 4))
            for position in range(len(children) - 1, -1, -1):
                child = children[position]
                context = _normalized(outside[parent] * prefix[position] * suffix)[0]
                denominator = _sum_states(context * contributions[child])
                derivative = partials[child] @ (self.model._q @ transitions[child]).T
                score = np.zeros(m)
                np.divide(
                    _sum_states(context * derivative),
                    denominator,
                    out=score,
                    where=active,
                )
                scores[child] = counts @ score
                if model_derivatives is not None:
                    weights = np.zeros(m)
                    np.divide(counts, denominator, out=weights, where=active)
                    sensitivity = context.T @ (partials[child] * weights[:, None])
                    self.model_scores += np.einsum(
                        "ij,kij->k", sensitivity, transition_derivatives[child]
                    )
                if self.children[child]:
                    outside[child] = _normalized(context @ transitions[child])[0]
                if position:
                    suffix = _normalized(suffix * contributions[child])[0]
            outside[parent] = None
        return site, scores


def sequence_tree_loglikelihood(
    tree,
    alignment,
    *,
    model=None,
    ambiguity="likelihood",
    rate_mixture=None,
    full=False,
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
    rate_mixture is an optional fixed SiteRateMixture. A category applies to
    each site across all edges; likelihoods sum over categories per site before
    logging. Rates have weighted mean one. None preserves homogeneous rates.
    Full results include the immutable rate_mixture used.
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
    context = _SequencePruning(tree, alignment, model, ambiguity, rate_mixture)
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
        rate_mixture=context.rate_mixture,
        ignored_root_stem=tree.treenode.dist,
    )


def fit_sequence_tree(
    tree,
    alignment,
    *,
    model=None,
    ambiguity="likelihood",
    rate_mixture=None,
    max_length=10.0,
    fit_parameters=(),
    fit_alpha=False,
    alpha_bounds=(0.05, 100.0),
    kappa_bounds=(1e-3, 1e3),
    min_frequency=1e-6,
    exchangeability_bounds=(1e-3, 1e3),
    max_iter=500,
    tol=1e-6,
    full=False,
):
    """Fit nonnegative branch lengths on a fixed topology using sequence likelihood.

    Model, alignment, ambiguity and rate_mixture semantics match
    sequence_tree_loglikelihood. Mixtures remain fixed unless fit_alpha=True
    selects the shape of a SiteRateMixture.discrete_gamma mixture (at least two
    categories). alpha_bounds defaults to (0.05, 100); the supplied shape must
    lie within these finite positive bounds. Category count stays fixed. Alpha
    is optimized on a log scale; category-rate derivatives are numerical and
    combined with analytical edge scores, then independently checked against
    whole-likelihood differences. Boundary and locally flat estimates warn;
    these checks do not supply confidence intervals or establish identifiability.
    Full results include rate_mixture for reproducible rescoring.
    At least two tips and some jointly observed sites are needed; tips with no
    usable observations are rejected. By default only lengths are fitted.
    fit_parameters can select "base_frequencies" for F81/HKY85/TN93/GTR,
    "kappa" for K80/HKY85/TN93, or "exchangeabilities" for GTR. TN93 fits both
    AG and CT transition ratios separately. GTR fits five positive log-ratios
    relative to GT=1; the common rate scale is not estimated. Its five ratios
    use exchangeability_bounds (default 1e-3 to 1e3); starting ratios must lie
    within the bounds. Full fitted GTR parameter tables report r_AC through
    r_GT, with the GT reference marked unestimated. Unselected parameters stay fixed.
    kappa_bounds constrains estimated kappa; min_frequency constrains estimated
    frequencies. Starting values must already satisfy these numerical constraints
    (frequencies strictly exceed the floor); they are not priors. Model gradients
    are analytic and independently checked by finite differences. Two deterministic
    model starts
    (supplied and neutral) are tried; the best verified solution is returned.
    Negative input lengths are rejected; nonnegative distance refitting can
    initialize a NJ/BIONJ tree that has negative estimates.

    Each identifiable unrooted split has one fitted length. Binary-root halves
    and serial unary edges share its sum, allocated proportional to starting
    lengths (equally if all zero). Root stems and incoming edges above all tips
    remain unchanged. Topology, child order, names, features and indices are
    preserved in an independently owned tree; zero edges are not contracted.

    TOYTREE_BRANCH_BACKEND=coordinate optionally uses compiled scalar branch
    updates for fixed models on unrooted binary trees. It requires the optional
    acceleration extra. Unsupported structures and joint parameter fits retain
    the general solver; exhausted coordinate attempts fall back to it. All
    independent acceptance checks below still apply. The default is scipy.

    max_length is the positive upper bound on each fitted split sum, default 10;
    initial sums above it raise. L-BFGS-B uses analytical pruning gradients,
    with a checked SLSQP fallback for a stalled line search. A successful
    fallback with a remaining projected score above tolerance receives one
    L-BFGS-B refinement, bounded by max_iter. All stages count in solver work;
    no refinement relaxes acceptance criteria. Separate finite
    differences and feasible local perturbations verify the solution.
    Joint fits refine bound-aware numerical derivative steps until successive
    estimates converge independently of the analytic scores. The acceptance
    tolerance is unchanged. With full=True, solver['attempts'] records every
    start and optimizer stage; solver['verification'] records the selected
    fit's coordinate checks, thresholds, and verification evaluation count.
    Joint branch probes cache unchanged partial likelihoods at each fitted
    model/mixture; parameter probes and multi-edge groups use full pruning.
    Cached baseline values must agree with the fresh full likelihood within
    1e-10 per site. The backend and baseline errors are included in verification
    diagnostics. Caches are released between starts; final scores use full pruning.
    Numerical joint-optimization failures raise ToytreeError with a diagnostics
    attribute containing attempted stages and specific rejection reasons.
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
    branch_backend = setting("branch_backend")
    if branch_backend not in ("scipy", "coordinate"):
        raise ToytreeError("TOYTREE_BRANCH_BACKEND must be 'scipy' or 'coordinate'.")
    context = _SequencePruning(tree, alignment, model, ambiguity, rate_mixture)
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
        context.model,
        fit_parameters,
        kappa_bounds,
        min_frequency,
        exchangeability_bounds,
    )
    if not isinstance(fit_alpha, (bool, np.bool_)):
        raise ToytreeError("fit_alpha must be a boolean.")
    original_mixture = context.rate_mixture
    alpha_start, alpha_neutral, alpha_limits = [], [], []
    if fit_alpha:
        try:
            raw = np.asarray(alpha_bounds)
            if raw.shape != (2,) or raw.dtype.kind not in "iuf":
                raise ValueError
            alo, ahi = raw.astype(float)
            if not np.isfinite([alo, ahi]).all() or not 0 < alo < ahi:
                raise ValueError
        except (TypeError, ValueError) as exc:
            raise ToytreeError(
                "alpha_bounds requires two increasing finite positive values."
            ) from exc
        if original_mixture.alpha is None or len(original_mixture.rates) < 2:
            raise ToytreeError(
                "fit_alpha requires a discrete_gamma mixture "
                "with at least two categories."
            )
        if not alo <= original_mixture.alpha <= ahi:
            raise ToytreeError("Initial alpha must lie within alpha_bounds.")
        for endpoint in (alo, ahi):
            SiteRateMixture.discrete_gamma(endpoint, len(original_mixture.rates))
        alpha_start = [np.log(original_mixture.alpha)]
        alpha_neutral = [np.log(np.clip(1.0, alo, ahi))]
        alpha_limits = [(np.log(alo), np.log(ahi))]
    joint = bool(coordinates.selected) or fit_alpha
    nmodel = len(coordinates.starts)
    parameter_starts = np.concatenate([coordinates.starts, alpha_start])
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
    single_edges = _single_edge_indices(groups)
    bounds = [(0.0, float(max_length))] * ngroups + coordinates.bounds + alpha_limits
    starts = np.concatenate([starts, parameter_starts])

    def expand(values):
        result = lengths.copy()
        if single_edges is not None:
            result[single_edges] = values[:ngroups]
            return result
        for value, (_, indices), fraction in zip(values, groups, shares):
            result[indices] = value * fraction
        return result

    def objective(values, jac=True):
        context.model = coordinates.decode(values[ngroups : ngroups + nmodel])
        derivatives = (
            coordinates.derivatives(values[ngroups : ngroups + nmodel])
            if jac and coordinates.selected
            else None
        )
        rate_derivatives = None
        if fit_alpha:
            shape = float(np.exp(values[-1]))
            context.rate_mixture = SiteRateMixture.discrete_gamma(
                shape, len(original_mixture.rates)
            )
            if jac:
                # Differentiate only the scalar quadrature; pruning remains analytical.
                h = 1e-5
                a = SiteRateMixture.discrete_gamma(
                    shape * np.exp(-h), len(original_mixture.rates)
                )
                b = SiteRateMixture.discrete_gamma(
                    shape * np.exp(h), len(original_mixture.rates)
                )
                rate_derivatives = (np.array(b.rates) - a.rates) / (2 * h)
        site, score = context.evaluate(
            expand(values),
            gradient=jac,
            model_derivatives=derivatives,
            rate_derivatives=rate_derivatives,
        )
        value = -float(context.counts @ site) / context.nsites
        if not jac:
            return value
        if score is None:
            return value, np.zeros(len(values))
        gradient = (
            -score[single_edges] / context.nsites
            if single_edges is not None
            else np.array(
                [
                    -np.dot(score[indices], fraction) / context.nsites
                    for (_, indices), fraction in zip(groups, shares)
                ]
            )
        )
        if coordinates.selected:
            gradient = np.concatenate(
                [gradient, -context.model_scores / context.nsites]
            )
        if fit_alpha:
            gradient = np.append(gradient, -context.alpha_score / context.nsites)
        return value, gradient

    def verification_probes(values):
        """Cache branch probes at the freshly evaluated fitted model/mixture."""
        model, mixture = context.model, context.rate_mixture
        cache = FixedEdgeLikelihood(context, expand(values), groups, shares)

        def probe(index, length):
            # Parameter probes also use this context. Restore the cache's model
            # for transitions and multi-edge groups that require full pruning.
            context.model, context.rate_mixture = model, mixture
            return cache.objective(index, length)

        return probe

    initial = objective(starts, False)
    # Use an interior start when zero edges make the input likelihood impossible.
    start = (
        starts.copy()
        if np.isfinite(initial)
        else np.concatenate(
            [np.maximum(starts[:ngroups], min(0.1, max_length / 2)), parameter_starts]
        )
    )
    probes = [
        objective(
            np.concatenate([np.full(ngroups, min(t, max_length)), parameter_starts]),
            False,
        )
        for t in (
            min(1.0, max_length) * 0.01,
            min(1.0, max_length) * 0.1,
            min(1.0, max_length),
        )
    ]
    if np.isfinite(probes).all() and np.ptp(probes) < 1e-10:
        error = ToytreeError(
            "The sequence likelihood is numerically flat; lengths are not identifiable."
        )
        if joint:
            error.diagnostics = dict(
                attempts=[],
                verification=dict(
                    passed=False,
                    reasons=["initial_likelihood_flat"],
                    probe_range=float(np.ptp(probes)),
                    threshold=1e-10,
                ),
            )
        raise error
    check = max(1e-5, tol * 10)
    failed_starts = []
    if joint:
        neutral = np.concatenate([start[:ngroups], coordinates.neutral, alpha_neutral])
        candidates = [start]
        if not np.array_equal(start, neutral):
            candidates.append(neutral)
        fit, method, flat, violation, iterations, evaluations, failed_starts = (
            joint_fit(
                objective,
                candidates,
                bounds,
                initial,
                ngroups,
                max_iter,
                tol,
                probe_factory=verification_probes,
                coordinate_names=(
                    [f"split_{i}" for i in range(ngroups)]
                    + [f"log_{name}" for name in coordinates.rate_names]
                    + (
                        [f"frequency_logit_{base}" for base in "ACG"]
                        if "base_frequencies" in coordinates.selected
                        else []
                    )
                    + (["log_alpha"] if fit_alpha else [])
                ),
            )
        )
        values = fit.x
    else:
        fit = None
        method = "L-BFGS-B"
        coordinate_work = (0, 0)
        if branch_backend == "coordinate":
            try:
                from toytree.infer.src.likelihood._sequence_coordinate import (
                    coordinate_candidate,
                )
            except ImportError as exc:
                raise ToytreeError(
                    "The coordinate branch backend requires toytree[acceleration]."
                ) from exc
            candidate = coordinate_candidate(
                tree,
                context,
                start,
                groups,
                float(max_length),
                int(max_iter),
                check,
            )
            if candidate is not None:
                if candidate.success:
                    fit, method = candidate, "coordinate"
                else:
                    coordinate_work = (int(candidate.nit), int(candidate.nfev))
                    failed_starts.append(
                        dict(
                            method="coordinate",
                            message=str(candidate.message),
                            iterations=coordinate_work[0],
                            evaluations=coordinate_work[1],
                        )
                    )
        if fit is None:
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
        iterations = int(fit.nit) + coordinate_work[0]
        evaluations = int(fit.nfev) + coordinate_work[1]
        # Retry a finite abnormal line-search stop as well as false convergence
        # with a large projected score. Near an optimum, floating-point objective
        # changes can prevent L-BFGS-B from finding an acceptable step. This is
        # only a new solver attempt: success and all independent checks below
        # remain required. Iteration-limit and nonfinite failures are not retried.
        projected_start = np.asarray(fit.jac).copy()
        projected_start[(fit.x <= 1e-8) & (projected_start > 0)] = 0
        projected_start[(fit.x >= max_length - 1e-8) & (projected_start < 0)] = 0
        if (
            np.isfinite(fit.fun)
            and np.isfinite(fit.x).all()
            and (
                (fit.success and np.max(np.abs(projected_start)) > check)
                or (not fit.success and "ABNORMAL" in str(fit.message).upper())
            )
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
            # SLSQP can stop on objective change while its score is still too
            # large. Restart curvature estimation once from this improved point;
            # use a fresh score rather than SLSQP's possibly stale final jac.
            if fit.success and np.isfinite(fit.fun):
                value, score = objective(fit.x)
                projected = score.copy()
                projected[(fit.x <= 1e-8) & (score > 0)] = 0
                projected[(fit.x >= max_length - 1e-8) & (score < 0)] = 0
                if (
                    np.isfinite(value)
                    and np.isfinite(score).all()
                    and np.max(np.abs(projected)) > check
                ):
                    fit = minimize(
                        objective,
                        fit.x,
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
                    method = "L-BFGS-B (after SLSQP fallback)"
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
        probes = FixedEdgeLikelihood(context, expand(values), groups, shares)
        finite_gradient, flat = [], []
        improvement = 0.0
        for i, x in enumerate(values):
            h = max(1e-6, abs(x) * 1e-4)
            lo, hi = max(0.0, x - h), min(max_length, x + h)
            fa, fb = probes.objective(i, lo), probes.objective(i, hi)
            finite_gradient.append((fb - fa) / (hi - lo))
            improvement = max(improvement, value - min(fa, fb))
            hflat = min(max_length / 4, max(0.01, abs(x) * 0.1))
            flat.append(
                abs(probes.objective(i, max(0.0, x - hflat)) - value) < 1e-12
                and abs(probes.objective(i, min(max_length, x + hflat)) - value) < 1e-12
            )
        del probes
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
    context.model = coordinates.decode(values[ngroups : ngroups + nmodel])
    parameter_table = coordinates.table(context.model, flat[ngroups : ngroups + nmodel])
    if fit_alpha:
        context.rate_mixture = SiteRateMixture.discrete_gamma(
            float(np.exp(values[-1])), len(original_mixture.rates)
        )
    if original_mixture.alpha is not None:
        shape = context.rate_mixture.alpha
        parameter_table.loc["alpha"] = dict(
            initial=original_mixture.alpha,
            fitted=shape,
            estimated=fit_alpha,
            lower=alo if fit_alpha else np.nan,
            upper=ahi if fit_alpha else np.nan,
            at_bound=bool(
                fit_alpha and (shape <= alo * (1 + 1e-5) or shape >= ahi * (1 - 1e-5))
            ),
            locally_flat=bool(flat[-1]) if fit_alpha else False,
        )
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
        rate_mixture=context.rate_mixture,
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
            attempted_starts=len(candidates) if joint else 1,
            projected_gradient=violation,
            optimality_tolerance=check,
            max_length=float(max_length),
            message=str(fit.message),
            **(
                {"attempts": fit.attempts, "verification": fit.verification}
                if joint and hasattr(fit, "attempts")
                else {}
            ),
        ),
    )
    return output if full else result
