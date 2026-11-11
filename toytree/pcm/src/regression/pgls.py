#!/usr/bin/env python

"""Linear-time phylogenetic GLS via pruning recursions.

This module implements a pruning-based Gaussian phylogenetic linear model
backend inspired by Ho and Ane (2014). The phase-1 public API is ``pgls()``,
which fits a PGLS model for a continuous response using a
Patsy formula and Pagel's lambda optimization.

The implementation avoids constructing an ``N x N`` phylogenetic covariance
matrix in the core likelihood / normal-equation calculations by using a
postorder pruning recursion to evaluate bilinear forms of the type
``a.T @ V^-1 @ b`` and ``log|V|`` in linear time in the number of tips.
"""

from __future__ import annotations

import html
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Mapping

import numpy as np
import pandas as pd
from pandas import CategoricalDtype
from patsy import PatsyError, dmatrices
from scipy.optimize import minimize_scalar
from scipy.stats import norm, t

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import (
    positive_float,
    tip_dataframe,
    validate_design,
    validate_tree,
)
from toytree.utils.src.exceptions import ToytreeError

if TYPE_CHECKING:
    from toytree.core import ToyTree

__all__ = [
    "PCMPGLSResult",
    "PCMPGLSPruningModel",
    "pgls",
]


@dataclass
class PCMPGLSResult:
    """Container for pruning-based PGLS fit results.

    The object stores coefficient estimates, uncertainty summaries, fitted
    values, residuals, and model-level likelihood metadata. It implements
    terminal and notebook display helpers through ``__repr__`` and
    ``_repr_html_``.
    """

    params: pd.Series
    bse: pd.Series
    vcov: pd.DataFrame
    fittedvalues: pd.Series
    resid: pd.Series
    log_likelihood: float
    sigma2: float
    lambda_: float
    lambda_optimized: bool
    lambda_bounds: tuple[float, float]
    nobs: int
    response_name: str
    design_columns: list[str]
    converged: bool
    optimizer_message: str

    sigma2_ml: float = np.nan
    df_resid: int = 0
    uncertainty: str = "conditional normal approximation"
    retained_tips: tuple = ()
    dropped_tips: tuple = ()
    normalization_height: float = np.nan
    observation_variances: pd.Series = field(
        default_factory=lambda: pd.Series(dtype=float)
    )
    diagnostics: dict = field(default_factory=dict)
    _model: Any = field(default=None, repr=False)

    def conf_int(self, level=0.95):
        """Coefficient intervals: exact t for fixed covariance without error.

        Other fits use a conditional normal approximation that ignores
        uncertainty in estimated covariance parameters. See ``bootstrap``.
        """
        if not np.isfinite(level) or not 0 < level < 1:
            raise ToytreeError("level must be between zero and one.")
        distribution = t(self.df_resid) if self.uncertainty == "exact t" else norm
        radius = distribution.ppf((1 + level) / 2) * self.bse
        return pd.DataFrame(
            {"lower": self.params - radius, "upper": self.params + radius}
        )

    def bootstrap(self, nrep=999, level=0.95, seed=None):
        """Parametric percentile intervals with covariance parameters refitted.

        Simulate on the retained species using the fitted ML process variance
        and known observation error. All requested replicates are recorded;
        any failure withholds intervals instead of silently selecting successes.
        These are plug-in bootstrap intervals, not guaranteed exact intervals.
        """
        from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
        from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree

        nrep = validate_positive_int(nrep, "nrep")
        self.conf_int(level)
        model = self._model
        if model is None:
            raise ToytreeError("Bootstrap requires the original fitted model.")
        V = get_vcv_matrix_from_tree(model.tree)
        C = self.lambda_ * V
        np.fill_diagonal(C, np.diag(V))
        C = self.sigma2_ml * C + np.diag(model._y_obs_var)
        factor = np.linalg.cholesky(C)
        rng = get_rng(seed)
        records = []
        for index in range(nrep):
            y = model.ymat.copy()
            y.iloc[:, 0] = self.fittedvalues.to_numpy() + factor @ rng.normal(
                size=self.nobs
            )
            try:
                fitted = PCMPGLSPruningModel(
                    model.tree, y, model.xmat, model._y_obs_var, model.epsilon
                ).fit(None if self.lambda_optimized else self.lambda_)
                if not fitted.converged:
                    raise ToytreeError(fitted.optimizer_message)
                records.append(
                    dict(
                        replicate=index,
                        success=True,
                        error=None,
                        lambda_=fitted.lambda_,
                        params=fitted.params.to_dict(),
                    )
                )
            except (ValueError, np.linalg.LinAlgError, ToytreeError) as error:
                records.append(dict(replicate=index, success=False, error=str(error)))
        draws = pd.DataFrame(records)
        intervals = None
        if draws.success.all():
            intervals = (
                pd.DataFrame(draws.params.tolist())[self.design_columns]
                .quantile([(1 - level) / 2, (1 + level) / 2])
                .T
            )
            intervals.columns = ["lower", "upper"]
        return {
            "intervals": intervals,
            "replicates": draws,
            "complete": bool(draws.success.all()),
            "level": level,
        }

    def _coef_table(self) -> pd.DataFrame:
        """Return a compact coefficient summary table for display."""
        coef = self.params.astype(float)
        se = self.bse.reindex(coef.index).astype(float)
        zvals = pd.Series(np.nan, index=coef.index, dtype=float)
        mask = se.to_numpy() != 0
        if np.any(mask):
            zvals.iloc[mask] = coef.iloc[mask] / se.iloc[mask]
        distribution = t(self.df_resid) if self.uncertainty == "exact t" else norm
        pvals = pd.Series(
            2.0 * distribution.sf(np.abs(zvals.to_numpy())), index=coef.index
        )
        return pd.DataFrame(
            {
                "coef": coef,
                "std err": se,
                ("t" if self.uncertainty == "exact t" else "z"): zvals,
                "p": pvals,
            }
        )

    def _r_squared(self) -> float:
        """Return a simple response-scale coefficient of determination."""
        y = self.fittedvalues.to_numpy(dtype=float) + self.resid.to_numpy(dtype=float)
        yhat = self.fittedvalues.to_numpy(dtype=float)
        denom = np.sum((y - np.mean(y)) ** 2)
        if denom <= 0:
            return np.nan
        return float(1.0 - (np.sum((y - yhat) ** 2) / denom))

    @staticmethod
    def _fmt(value: Any) -> str:
        """Format scalar values compactly for text and HTML summaries."""
        if isinstance(value, (bool, np.bool_)):
            return str(bool(value))
        if value is None:
            return "None"
        try:
            if np.isscalar(value) and np.isfinite(value):
                return f"{float(value):.6g}"
        except Exception:
            pass
        return str(value)

    def __repr__(self) -> str:
        """Return a statsmodels-like compact text summary."""
        lines = ["PCMPGLSResult", "-" * 10]
        lines.append(
            f"response={self.response_name}  nobs={self.nobs}  "
            f"k_params={len(self.design_columns)}"
        )
        lines.append(
            "lambda="
            f"{self._fmt(self.lambda_)}  optimized={self.lambda_optimized}  "
            f"bounds=({self._fmt(self.lambda_bounds[0])}, "
            f"{self._fmt(self.lambda_bounds[1])})"
        )
        lines.append(
            f"log_likelihood={self._fmt(self.log_likelihood)}  "
            f"sigma2={self._fmt(self.sigma2)}  "
            f"R_squared={self._fmt(self._r_squared())}  "
            f"converged={self.converged}"
        )
        if self.optimizer_message:
            lines.append(f"optimizer_message={self.optimizer_message}")
        lines.append("")
        lines.append(f"Coefficients ({self.uncertainty}; df_resid={self.df_resid})")
        tbl = self._coef_table().copy()
        for col in tbl.columns:
            tbl[col] = tbl[col].map(self._fmt)
        lines.append(tbl.to_string())
        return "\n".join(lines)

    def _repr_html_(self) -> str:
        """Return a notebook-friendly HTML summary."""
        tbl = self._coef_table().round(6)
        rows = [
            ("response", self.response_name),
            ("nobs", self.nobs),
            ("k_params", len(self.design_columns)),
            ("lambda", self._fmt(self.lambda_)),
            ("lambda_optimized", self.lambda_optimized),
            (
                "lambda_bounds",
                f"({self._fmt(self.lambda_bounds[0])}, "
                f"{self._fmt(self.lambda_bounds[1])})",
            ),
            ("log_likelihood", self._fmt(self.log_likelihood)),
            ("sigma2", self._fmt(self.sigma2)),
            ("sigma2_ml", self._fmt(self.sigma2_ml)),
            ("uncertainty", self.uncertainty),
            ("df_resid", self.df_resid),
            ("R_squared", self._fmt(self._r_squared())),
            ("converged", self.converged),
        ]
        meta_html = "".join(
            (
                "<tr>"
                + "<th style='text-align:left;padding:2px 8px 2px 0;'>"
                + html.escape(str(k))
                + "</th>"
                + "<td style='text-align:left;padding:2px 0;'>"
                + html.escape(str(v))
                + "</td>"
                + "</tr>"
            )
            for k, v in rows
        )
        msg_html = ""
        if self.optimizer_message:
            msg_html = (
                "<div style='margin-top:6px;'>"
                "<strong>optimizer_message:</strong> "
                f"{html.escape(self.optimizer_message)}"
                "</div>"
            )
        coef_html = tbl.to_html(border=0, classes="toytree-pgls-coef")
        return (
            "<div style='font-family:sans-serif;line-height:1.3;'>"
            "<div style='font-weight:600;margin-bottom:4px;'>PCMPGLSResult</div>"
            "<table style='border-collapse:collapse;margin-bottom:6px;'>"
            f"{meta_html}</table>"
            f"{coef_html}"
            f"{msg_html}</div>"
        )


@dataclass
class _ProfileStats:
    """Internal profiled-Gaussian statistics at a fixed lambda."""

    beta: np.ndarray
    xt_vinv_x: np.ndarray
    rss: float
    logdet: float
    llf: float
    process_variance: float | None = None


def _build_design(
    formula: str,
    tip_data: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return Patsy response and design matrices after dropping missing rows."""
    try:
        ymat, xmat = dmatrices(formula, data=tip_data, return_type="dataframe")
    except PatsyError as exc:
        raise ToytreeError(f"Invalid formula or data for pgls: {exc}") from exc
    return ymat, xmat


def _check_response_is_continuous(
    formula: str,
    tip_data: pd.DataFrame,
    ymat: pd.DataFrame,
) -> None:
    """Raise if the dependent variable is categorical."""
    lhs = formula.split("~", 1)[0].strip()

    # Patsy expands categorical responses to multiple columns. This phase-1
    # engine supports a single continuous response only.
    if ymat.shape[1] != 1:
        raise ToytreeError(
            "pgls is not suitable for categorical dependent variables (Y); "
            "consider phylogenetic logistic regression."
        )

    if lhs in tip_data.columns:
        series = tip_data[lhs]
        if isinstance(series.dtype, CategoricalDtype):
            raise ToytreeError(
                "pgls is not suitable for categorical dependent variables "
                "(Y); consider phylogenetic logistic regression."
            )
        if pd.api.types.is_bool_dtype(series):
            raise ToytreeError(
                "pgls is not suitable for categorical dependent variables "
                "(Y); consider phylogenetic logistic regression."
            )
        if pd.api.types.is_object_dtype(series):
            non_missing = series.dropna()
            if non_missing.empty or non_missing.map(lambda x: isinstance(x, str)).all():
                raise ToytreeError(
                    "pgls is not suitable for categorical dependent "
                    "variables (Y); consider phylogenetic logistic regression."
                )

    if not np.issubdtype(ymat.dtypes.iloc[0], np.number):
        raise ToytreeError(
            "pgls is not suitable for categorical dependent variables (Y); "
            "consider phylogenetic logistic regression."
        )


def _max_lambda(tree: ToyTree) -> float:
    """Return a tree-specific upper bound on Pagel's lambda."""
    from toytree.pcm.src.signal.phylosignal_lambda import max_λ

    return max_λ(tree)


def _coerce_tip_stderr_series(
    tree: ToyTree,
    y_stderr: str | Mapping | pd.Series | None,
    tip_data: pd.DataFrame | None = None,
) -> pd.Series:
    """Return tip-aligned response standard errors indexed by tip labels."""
    tip_labels = tree.get_tip_labels()
    out = pd.Series(np.nan, index=tip_labels, dtype=float, name="y_stderr")
    if y_stderr is None:
        return out
    if isinstance(y_stderr, str):
        # When data is provided to pgls/infer wrappers, users expect that all
        # formula inputs and associated response uncertainty come from that
        # table only (no tree fallback). Prefer the aligned tip table column.
        if tip_data is not None and y_stderr in tip_data.columns:
            ser = tip_data[y_stderr].copy()
            ser.index = tip_labels
            return pd.to_numeric(ser, errors="raise")
        ser = tree.get_node_data(y_stderr, missing=np.nan).iloc[: tree.ntips].copy()
        ser.index = tip_labels
        return pd.to_numeric(ser, errors="raise")
    from toytree.pcm.src._shared._inference_utils import align_series

    if isinstance(y_stderr, Mapping) and not isinstance(y_stderr, pd.Series):
        y_stderr = pd.Series(y_stderr)
    aligned = align_series(tree, y_stderr, numeric=True)
    out.iloc[:] = aligned.iloc[: tree.ntips].to_numpy()
    return out


def _validate_stderr_to_variance(y_stderr: pd.Series) -> np.ndarray:
    """Validate response standard errors and return squared observation variances."""
    arr = pd.to_numeric(y_stderr, errors="coerce").to_numpy(dtype=float)
    bad_inf = np.isinf(arr)
    if np.any(bad_inf):
        raise ToytreeError("y_stderr values must be finite when provided.")
    bad_neg = np.isfinite(arr) & (arr < 0)
    if np.any(bad_neg):
        raise ToytreeError("y_stderr values must be non-negative.")
    arr = np.nan_to_num(arr, nan=0.0)
    return arr**2


def _prepare_pgls_inputs(
    tree: ToyTree,
    formula: str,
    data: pd.DataFrame | None,
    y_stderr: str | Mapping | pd.Series | None,
    epsilon: float,
) -> tuple[ToyTree, pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Prepare aligned fit-tree, design matrices, and tip observation variances."""
    if not isinstance(formula, str) or not formula.strip():
        raise ToytreeError("formula must be a non-empty str")

    # Rescale and clamp the working tree before building pruning recursions.
    validate_tree(tree)
    epsilon = positive_float(epsilon, "epsilon")
    if tree.treenode.height <= 0:
        raise ToytreeError("Tree root height must be positive for normalization.")
    work_tree = tree.mod.edges_scale_to_root_height(1.0)
    for node in work_tree:
        if node._dist <= 0:
            node._dist = float(epsilon)
    work_tree._update()

    tip_data = tip_dataframe(work_tree, data)
    ymat, xmat = _build_design(formula, tip_data)
    _check_response_is_continuous(formula, tip_data, ymat)

    if ymat.shape[0] == 0:
        raise ToytreeError(
            "No rows remain after applying formula and dropping missing values."
        )
    if ymat.shape[0] < 2:
        raise ToytreeError("At least two observed tips are required for pgls.")

    y_stderr_tips = _coerce_tip_stderr_series(
        work_tree,
        y_stderr,
        tip_data=tip_data,
    ).reindex(tip_data.index)

    # Patsy drops rows in-place relative to the tip-order dataframe. We prune a
    # temporary tree to the exact retained tips so all pruning vectors map
    # directly to subtree tip idx order with no missing-tip bookkeeping.
    kept_tips = list(ymat.index)
    dropped = [lab for lab in work_tree.get_tip_labels() if lab not in set(kept_tips)]
    fit_tree = work_tree if not dropped else work_tree.mod.drop_tips(*dropped)
    x_design_info = getattr(xmat, "design_info", None)
    ymat = ymat.loc[fit_tree.get_tip_labels()]
    xmat = xmat.loc[fit_tree.get_tip_labels()]
    if x_design_info is not None:
        # Pandas row selection drops ad-hoc attributes; reattach Patsy design
        # metadata so downstream node-state inference can rebuild predictor
        # design rows for internal nodes using the fitted coding scheme.
        xmat.design_info = x_design_info
    y_obs_var = _validate_stderr_to_variance(
        y_stderr_tips.loc[fit_tree.get_tip_labels()]
    )
    return fit_tree, ymat, xmat, y_obs_var


class PhyloPruningEngine:
    """Pruning-based linear algebra engine for Gaussian phylogenetic models.

    Parameters
    ----------
    tree : ToyTree
        Rooted tree containing only the observed tips used in the model fit.
    epsilon : float, default=1e-12
        Minimum positive edge length used to clamp zero edge lengths
        for numerical stability.
    """

    def __init__(self, tree: ToyTree, epsilon: float = 1e-12):
        self.tree = validate_tree(tree)
        self.epsilon = positive_float(epsilon, "epsilon")
        self.ntips = tree.ntips
        self.nnodes = tree.nnodes
        self.root_idx = tree.treenode.idx
        self.parent_idx = np.full(self.nnodes, -1, dtype=int)
        self.dist_by_child = np.zeros(self.nnodes, dtype=float)
        self.root_to_node = np.zeros(self.nnodes, dtype=float)
        self.tip_root_dists = np.zeros(self.ntips, dtype=float)
        self.postorder = []
        self.children = [[] for _ in range(self.nnodes)]
        self._build_topology_arrays()
        # Positive roundoff at a singular lambda endpoint is not an admissible
        # Gaussian covariance. Scale the tolerance to normalized branch units.
        self.variance_tolerance = (
            np.finfo(float).eps * self.ntips * np.max(self.tip_root_dists)
        )

    def _build_topology_arrays(self) -> None:
        """Cache traversal and edge arrays used in pruning recursions."""
        # The engine assumes tips are indexed 0..ntips-1 in toytree's standard
        # node ordering. This is relied on to index leaf payload vectors fast.
        for tidx in range(self.ntips):
            if self.tree[tidx].idx != tidx:
                raise ToytreeError("PhyloPruningEngine requires standard tip idxs.")

        for node in self.tree.traverse("preorder"):
            self.parent_idx[node.idx] = -1 if node.up is None else node.up.idx
            if node.up is not None:
                self.children[node.up.idx].append(node.idx)
                self.dist_by_child[node.idx] = max(float(node.dist), self.epsilon)
                self.root_to_node[node.idx] = (
                    self.root_to_node[node.up.idx] + self.dist_by_child[node.idx]
                )
            if node.idx < self.ntips:
                self.tip_root_dists[node.idx] = self.root_to_node[node.idx]

        self.postorder = [node.idx for node in self.tree.traverse("postorder")]

    def _leaf_nugget(self, lambda_: float) -> np.ndarray:
        """Return tip-specific residual variances induced by Pagel's lambda."""
        # Lambda scales shared covariance. The diagonal is preserved by adding a
        # tip-specific independent variance term (the "nugget").
        return (1.0 - float(lambda_)) * self.tip_root_dists

    def bilinear_and_logdet(
        self,
        a: np.ndarray,
        b: np.ndarray,
        lambda_: float,
        obs_var: np.ndarray | None = None,
    ) -> tuple[float, float]:
        """Return ``a.T @ V^-1 @ b`` and ``log|V|`` using a pruning recursion."""
        a = np.asarray(a, dtype=float)
        b = np.asarray(b, dtype=float)
        if a.shape != (self.ntips,) or b.shape != (self.ntips,):
            raise ToytreeError("Pruning vectors must have length equal to ntips.")

        V = np.zeros(self.nnodes, dtype=float)
        Za = np.zeros(self.nnodes, dtype=float)
        Zb = np.zeros(self.nnodes, dtype=float)
        logdet = 0.0
        quad = 0.0
        lam = float(lambda_)
        leaf_nugget = self._leaf_nugget(lam)
        if obs_var is not None:
            obs_var = np.asarray(obs_var, dtype=float)
            if obs_var.shape != (self.ntips,):
                raise ToytreeError("obs_var must have length ntips.")
            if np.any(~np.isfinite(obs_var)) or np.any(obs_var < 0):
                raise ToytreeError("obs_var must be finite and non-negative.")
            # Response measurement-error variance contributes only to tip
            # diagonals, so it enters the recursion as an added leaf nugget.
            leaf_nugget = leaf_nugget + obs_var

        for idx in self.postorder:
            child_idxs = self.children[idx]

            if idx < self.ntips and not child_idxs:
                # Leaf payloads are initialized with observed vector values and
                # a lambda-dependent tip nugget that preserves the diagonal of
                # Pagel's transformed covariance matrix.
                V[idx] = leaf_nugget[idx]
                Za[idx] = a[idx]
                Zb[idx] = b[idx]
                continue

            if not child_idxs:
                raise ToytreeError("Encountered an unexpected non-tip leaf node.")

            # Each child subtree sends a Gaussian message to the current node.
            # The message variance is the child subtree variance plus the edge
            # variance on the branch entering that child.
            first = child_idxs[0]
            w = V[first] + lam * self.dist_by_child[first]
            if w <= self.variance_tolerance or not np.isfinite(w):
                raise np.linalg.LinAlgError("Non-positive pruning variance.")
            za = Za[first]
            zb = Zb[first]

            # For polytomies, we combine child messages sequentially. This is
            # algebraically equivalent to integrating all children jointly but
            # keeps the recursion simple and linear in the number of children.
            for cidx in child_idxs[1:]:
                w2 = V[cidx] + lam * self.dist_by_child[cidx]
                if w2 <= self.variance_tolerance or not np.isfinite(w2):
                    raise np.linalg.LinAlgError("Non-positive pruning variance.")
                z2a = Za[cidx]
                z2b = Zb[cidx]
                den = w + w2
                if den <= 0 or not np.isfinite(den):
                    raise np.linalg.LinAlgError("Invalid pruning denominator.")

                quad += ((za - z2a) * (zb - z2b)) / den
                logdet += float(np.log(den))

                w_new = (w * w2) / den
                za_new = (za * w2 + z2a * w) / den
                zb_new = (zb * w2 + z2b * w) / den
                w, za, zb = w_new, za_new, zb_new

            V[idx] = w
            Za[idx] = za
            Zb[idx] = zb

        vroot = V[self.root_idx]
        if vroot <= self.variance_tolerance or not np.isfinite(vroot):
            raise np.linalg.LinAlgError("Invalid root pruning variance.")

        # The final root term closes the recursion and yields the full bilinear
        # form and determinant for the observed-tip covariance matrix.
        quad += (Za[self.root_idx] * Zb[self.root_idx]) / vroot
        logdet += float(np.log(vroot))

        if not (np.isfinite(quad) and np.isfinite(logdet)):
            raise np.linalg.LinAlgError("Non-finite pruning result.")
        return float(quad), float(logdet)

    def gram_and_logdet(self, values, lambda_):
        """Return all column bilinear products in one pruning traversal.

        The rank-one message updates are the scalar bilinear recursion applied
        simultaneously to every column pair. This preserves O(n p^2) work and
        O(n p) message storage without constructing a dense tip covariance.
        """
        values = np.asarray(values, dtype=float)
        if values.ndim != 2 or values.shape[0] != self.ntips:
            raise ToytreeError("Pruning matrix must have one row per tip.")
        ncols = values.shape[1]
        variance = np.zeros(self.nnodes)
        messages = np.zeros((self.nnodes, ncols))
        messages[: self.ntips] = values
        gram = np.zeros((ncols, ncols))
        logdet = 0.0
        nugget = self._leaf_nugget(lambda_)
        for idx in self.postorder:
            children = self.children[idx]
            if idx < self.ntips:
                variance[idx] = nugget[idx]
                continue
            first = children[0]
            weight = variance[first] + lambda_ * self.dist_by_child[first]
            if weight <= self.variance_tolerance or not np.isfinite(weight):
                raise np.linalg.LinAlgError("Non-positive pruning variance.")
            message = messages[first].copy()
            for child in children[1:]:
                other = variance[child] + lambda_ * self.dist_by_child[child]
                if other <= self.variance_tolerance or not np.isfinite(other):
                    raise np.linalg.LinAlgError("Non-positive pruning variance.")
                denominator = weight + other
                difference = message - messages[child]
                gram += np.outer(difference, difference) / denominator
                logdet += np.log(denominator)
                message = (message * other + messages[child] * weight) / denominator
                weight = weight * other / denominator
            variance[idx] = weight
            messages[idx] = message
        root_variance = variance[self.root_idx]
        if root_variance <= self.variance_tolerance or not np.isfinite(root_variance):
            raise np.linalg.LinAlgError("Invalid root pruning variance.")
        gram += (
            np.outer(messages[self.root_idx], messages[self.root_idx]) / root_variance
        )
        logdet += np.log(root_variance)
        if not np.isfinite(gram).all() or not np.isfinite(logdet):
            raise np.linalg.LinAlgError("Non-finite pruning result.")
        return gram, float(logdet)


class PCMPGLSPruningModel:
    """Gaussian PGLS fitted using pruning-based linear algebra."""

    def __init__(
        self,
        tree: ToyTree,
        ymat: pd.DataFrame,
        xmat: pd.DataFrame,
        y_obs_var: np.ndarray | None = None,
        epsilon: float = 1e-12,
    ):
        self.tree = tree
        self.ymat = ymat
        self.xmat = xmat
        self.epsilon = float(epsilon)
        self.response_name = ymat.columns[0]
        self.tip_labels = list(ymat.index)
        self.engine = PhyloPruningEngine(tree, epsilon=self.epsilon)
        self._y = ymat.iloc[:, 0].to_numpy(dtype=float)
        self._X = xmat.to_numpy(dtype=float)
        self._y_obs_var = np.zeros(self._y.size) if y_obs_var is None else y_obs_var
        self.nobs, self.ncoef = self._X.shape
        validate_design(self._X, self._y)

    def _profile_stats(self, lambda_: float) -> _ProfileStats:
        """Return profiled Gaussian statistics at a fixed lambda."""
        if self._y_obs_var is not None and np.any(self._y_obs_var):
            return self._profile_stats_with_error(lambda_)
        gram, logdet = self.engine.gram_and_logdet(
            np.column_stack((self._X, self._y)), lambda_
        )
        xt_vinv_x = gram[:-1, :-1]
        xt_vinv_y = gram[:-1, -1]

        beta = np.linalg.solve(xt_vinv_x, xt_vinv_y)

        resid = self._y - self._X.dot(beta)
        # Compute residual RSS directly, avoiding subtraction of large Gram terms.
        rss, _ = self.engine.bilinear_and_logdet(
            resid,
            resid,
            lambda_,
            obs_var=self._y_obs_var,
        )
        n = float(self.nobs)
        if rss <= 0 or not np.isfinite(rss):
            raise np.linalg.LinAlgError("Invalid residual sum of squares.")
        llf = -0.5 * (n * (np.log(2.0 * np.pi) + 1.0 + np.log(rss / n)) + logdet)

        return _ProfileStats(
            beta=beta,
            xt_vinv_x=xt_vinv_x,
            rss=float(rss),
            logdet=float(logdet),
            llf=float(llf),
        )

    def _profile_stats_with_error(self, lambda_):
        """Profile absolute error covariance C = sigma2 V_lambda + diag(SE**2)."""
        from scipy.linalg import cho_factor, cho_solve

        from toytree.pcm.src._shared.vcv import get_vcv_matrix_from_tree

        if not hasattr(self, "_error_vcv"):
            self._error_vcv = get_vcv_matrix_from_tree(self.tree)
        V = self._error_vcv * lambda_
        np.fill_diagonal(V, np.diag(self._error_vcv))
        E = np.diag(self._y_obs_var)

        def evaluate(rate):
            C = rate * V + E
            try:
                cf = cho_factor(C, lower=True)
                iX = cho_solve(cf, self._X)
                info = self._X.T @ iX
                beta = np.linalg.solve(info, self._X.T @ cho_solve(cf, self._y))
                resid = self._y - self._X @ beta
                quad = float(resid @ cho_solve(cf, resid))
                logdet = float(2 * np.log(np.diag(cf[0])).sum())
                llf = -0.5 * (self.nobs * np.log(2 * np.pi) + logdet + quad)
                return _ProfileStats(beta, info, quad, logdet, llf, rate)
            except np.linalg.LinAlgError:
                return None

        scale = max(float(np.var(self._y)), np.finfo(float).tiny)

        def objective(unit_rate):
            stats = evaluate(unit_rate * scale)
            return -stats.llf if stats is not None else np.inf

        upper = 1.0
        while upper < 1e8 and objective(2 * upper) < objective(upper):
            upper *= 2
        opt = minimize_scalar(objective, bounds=(0, 2 * upper), method="bounded")
        rate = min([0.0, float(opt.x)], key=objective) * scale
        stats = evaluate(rate)
        if not opt.success or stats is None or not np.isfinite(stats.llf):
            raise np.linalg.LinAlgError(
                "Failed to profile process variance with observation error."
            )
        return stats

    def _neg_loglik(self, lambda_: float) -> float:
        """Optimization objective: negative profiled log-likelihood."""
        try:
            stats = self._profile_stats(lambda_)
            np.linalg.cholesky(stats.xt_vinv_x)
        except (np.linalg.LinAlgError, ValueError, ToytreeError, ZeroDivisionError):
            return np.inf
        return np.inf if not np.isfinite(stats.llf) else -float(stats.llf)

    def fit(self, lambda_: float | None = None) -> PCMPGLSResult:
        """Fit the linear PGLS model with fixed or optimized Pagel's lambda."""
        upper = float(_max_lambda(self.tree))
        if not np.isfinite(upper) or upper <= 0:
            raise ToytreeError("Could not determine a valid upper bound for lambda.")
        bounds = (0.0, upper)

        failed_searches = 0
        if lambda_ is None:
            # Profile likelihood need not be unimodal. A single bounded search
            # can miss a narrow second maximum near a covariance boundary.
            grid = np.linspace(*bounds, 17)
            scores = np.array([self._neg_loglik(value) for value in grid])
            intervals = [
                (grid[i - 1], grid[i + 1])
                for i in range(1, 16)
                if scores[i] <= scores[i - 1]
                and scores[i] <= scores[i + 1]
                and (scores[i] < scores[i - 1] or scores[i] < scores[i + 1])
                and np.isfinite(scores[i])
            ]
            # Refine both boundary neighborhoods even when the boundary itself
            # is inadmissible and the coarse grid slopes toward another mode.
            for edge in [(grid[0], grid[1]), (grid[-2], grid[-1])]:
                if not any(lo <= edge[0] and hi >= edge[1] for lo, hi in intervals):
                    intervals.append(edge)
            if np.isfinite(scores).all() and np.ptp(scores) <= 1e-12 * max(
                1.0, np.max(np.abs(scores))
            ):
                intervals = []  # e.g. star-tree covariance is independent of lambda.
            candidates = [
                (float(value), float(score))
                for value, score in zip(grid, scores)
                if np.isfinite(score)
            ]
            for interval in intervals:
                opt = minimize_scalar(
                    self._neg_loglik, bounds=interval, method="bounded"
                )
                if opt.success and np.isfinite(opt.fun):
                    candidates.append((float(opt.x), float(opt.fun)))
                else:
                    failed_searches += 1
            if not candidates:
                raise ToytreeError(
                    "Failed to optimize lambda: no admissible Gaussian fit."
                )
            lambda_hat = min(candidates, key=lambda pair: pair[1])[0]
            lambda_optimized = True
            converged = failed_searches == 0
            optimizer_message = (
                "Profile grid and bounded local searches completed."
                if converged
                else (
                    f"{failed_searches} local searches failed; "
                    "best available candidate retained."
                )
            )
        else:
            if not np.isfinite(float(lambda_)):
                raise ToytreeError("lambda_ must be a finite float or None.")
            lambda_hat = float(lambda_)
            if lambda_hat < bounds[0] or lambda_hat > bounds[1]:
                raise ToytreeError(
                    f"lambda_ must be between 0 and max_lambda(tree)={upper:.6g}."
                )
            lambda_optimized = False
            optimizer_message = ""
            converged = True

        stats = self._profile_stats(lambda_hat)
        dof = max(self.nobs - self.ncoef, 1)
        sigma2 = (
            float(stats.rss / dof)
            if stats.process_variance is None
            else stats.process_variance
        )
        # Full-rank designs with admissible covariance have positive-definite
        # information. A pseudoinverse would conceal failed identification.
        try:
            from scipy.linalg import cho_factor, cho_solve

            factor = cho_factor(stats.xt_vinv_x, lower=True)
            xt_vinv_x_inv = cho_solve(factor, np.eye(self.ncoef))
        except np.linalg.LinAlgError as exc:
            raise ToytreeError(
                "Singular PGLS coefficient information; "
                "check the design and covariance."
            ) from exc
        vcov = (
            sigma2 * xt_vinv_x_inv if stats.process_variance is None else xt_vinv_x_inv
        )
        if not np.all(np.isfinite(vcov)) or np.any(np.diag(vcov) <= 0):
            raise ToytreeError(
                "PGLS covariance cannot provide finite positive uncertainty."
            )
        params = pd.Series(stats.beta, index=self.xmat.columns, name="coef")
        vcov_df = pd.DataFrame(vcov, index=self.xmat.columns, columns=self.xmat.columns)
        bse = pd.Series(np.sqrt(np.diag(vcov_df)), index=self.xmat.columns, name="bse")
        fitted = pd.Series(
            self._X.dot(stats.beta),
            index=self.tip_labels,
            name="fitted",
        )
        resid = pd.Series(
            self._y - fitted.to_numpy(),
            index=self.tip_labels,
            name="resid",
        )

        return PCMPGLSResult(
            params=params,
            bse=bse,
            vcov=vcov_df,
            fittedvalues=fitted,
            resid=resid,
            log_likelihood=float(stats.llf),
            sigma2=sigma2,
            lambda_=lambda_hat,
            lambda_optimized=lambda_optimized,
            lambda_bounds=bounds,
            nobs=int(self.nobs),
            response_name=self.response_name,
            design_columns=list(self.xmat.columns),
            converged=converged,
            optimizer_message=optimizer_message,
            sigma2_ml=float(stats.rss / self.nobs)
            if stats.process_variance is None
            else float(stats.process_variance),
            df_resid=self.nobs - self.ncoef,
            uncertainty="exact t"
            if not lambda_optimized and stats.process_variance is None
            else "conditional normal approximation",
            retained_tips=tuple(self.tip_labels),
            observation_variances=pd.Series(
                self._y_obs_var, index=self.tip_labels, dtype=float
            ),
            diagnostics={
                "failed_local_searches": failed_searches,
                "lambda_at_boundary": bool(
                    np.isclose(lambda_hat, 0, atol=1e-7)
                    or np.isclose(lambda_hat, upper, atol=1e-7)
                ),
                "lambda_profile_flat": bool(
                    lambda_optimized
                    and np.isfinite(scores).all()
                    and np.ptp(scores) < 1e-8
                ),
                "information_condition": float(np.linalg.cond(stats.xt_vinv_x)),
                "process_variance_at_zero": bool(stats.process_variance == 0),
            },
            _model=self,
        )


@add_subpackage_method(PhyloCompAPI)
def pgls(
    tree: ToyTree,
    formula: str,
    data: pd.DataFrame | None = None,
    lambda_: float | None = None,
    y_stderr: str | Mapping | pd.Series | None = None,
    epsilon: float = 1e-12,
) -> PCMPGLSResult:
    """Fit a linear-time phylogenetic GLS model using pruning recursions.

    Branches are validated as finite and nonnegative before root-height-one
    normalization. epsilon is a finite positive approximation for zero paths;
    negative lengths are errors. Labeled rows align by exact node identity
    and duplicate aliases are rejected; Patsy drops rows missing formula
    variables. Designs must have finite values and full column rank with
    residual degrees of freedom. Pagel's covariance lambda is distinct from
    penalized-likelihood smoothing lambda. Permissible endpoints are evaluated.
    Coefficient units follow the response and predictor scales; sigma2 refers
    to the normalized tree. Fixed lambda without observation error uses exact
    finite-sample t inference. Other reported uncertainty conditions on estimated
    covariance parameters; converged and optimizer_message describe fitting.

    This function fits a Gaussian phylogenetic linear model for a continuous
    response using a Ho and Ane (2014)-style pruning recursion to avoid
    constructing a dense tip-by-tip covariance matrix in the core likelihood
    calculations. Predictors are specified with a Patsy formula, so both
    quantitative and categorical predictors are supported. This is the
    Gaussian-response method in ``toytree.pcm``; see also ``pglm`` for
    non-Gaussian response distributions (binomial, count, positive, and
    proportion models).

    The response variable must be continuous. Categorical responses (string,
    boolean, pandas categorical, or Patsy-expanded categorical response terms)
    are rejected because they require a different model family (for example,
    phylogenetic logistic regression).

    Parameters
    ----------
    tree : ToyTree
        Rooted phylogeny with branch lengths.
    formula : str
        Patsy / statsmodels-style formula, e.g. ``"y ~ x"`` or
        ``"y ~ C(group) + x"``.
    data : pandas.DataFrame or None, default=None
        Trait table aligned to tree tips by index. Tip names are preferred.
        Tip/node idx labels are also accepted. If ``None``, tip data are read
        from the tree.
    lambda_ : float or None, default=None
        Pagel's lambda. If ``None`` (default), lambda is optimized by maximum
        likelihood. If a float is provided, it is treated as a fixed value.
    y_stderr : str or Mapping or pandas.Series or None, default=None
        Standard error (SE) for observed response values on tips. Values are
        aligned to fit tips and internally converted to observation variances
        as ``SE**2``. Missing values are treated as ``0`` (exact observation).
        Error variances are absolute: C = sigma2 V_lambda + diag(SE**2).
        With nonzero errors, sigma2 is profiled by ML using a dense tip
        covariance and coefficient uncertainty conditions on this estimate.
        Without errors, reported sigma2 uses residual degrees of freedom.
        sigma2_ml always records the process variance used by the ML likelihood.
        conf_int() uses t or conditional normal intervals; bootstrap() refits
        covariance parameters in simulated datasets.
    epsilon : float, default=1e-12
        Positive floor used for zero branch paths during the pruning recursion.
        This is a numerical approximation; negative branches are rejected.

    Returns
    -------
    PCMPGLSResult
        A fitted pruning-based PGLS result object containing coefficient
        estimates, uncertainty summaries, fitted values, residuals, and model
        metadata including the fitted Pagel's lambda.

    Raises
    ------
    ToytreeError
        If the formula is invalid, data cannot be aligned to tree tips, the
        response variable is categorical, no rows remain after Patsy removes
        missing values, ``y_stderr`` is invalid, the lambda value is invalid,
        or lambda optimization fails.

    Notes
    -----
    The tree is internally rescaled to root height 1.0 before fitting to
    stabilize comparisons and lambda optimization. Tip rows dropped by Patsy
    are pruned from a temporary tree so the pruning engine operates only on the
    observed rows retained in the design matrix.

    See Also
    --------
    infer_node_states_pgls
        Fit a Gaussian PGLS model and infer/impute response states on tips and
        internal nodes using conditional Gaussian prediction.
    pglm
        Pruning-based phylogenetic generalized linear model for non-Gaussian
        response families.

    Examples
    --------
    >>> tree = toytree.rtree.unittree(ntips=20, seed=123)
    >>> dat = tree.pcm.simulate_multivariate_continuous_trait(
    ...     model="bm", params=np.diag([0.5, 1.0]), tips_only=True, seed=123
    ... )
    >>> fit = tree.pcm.pgls("t0 ~ t1", data=dat)
    >>> fit.params.index.tolist()
    ['Intercept', 't1']
    >>> fit.lambda_ >= 0
    True
    """
    fit_tree, ymat, xmat, y_obs_var = _prepare_pgls_inputs(
        tree=tree,
        formula=formula,
        data=data,
        y_stderr=y_stderr,
        epsilon=epsilon,
    )
    model = PCMPGLSPruningModel(
        fit_tree,
        ymat,
        xmat,
        y_obs_var=y_obs_var,
        epsilon=epsilon,
    )
    fit = model.fit(lambda_=lambda_)
    fit.normalization_height = float(tree.treenode.height)
    fit.dropped_tips = tuple(
        name for name in tree.get_tip_labels() if name not in fit.retained_tips
    )
    return fit
