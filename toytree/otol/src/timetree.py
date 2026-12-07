#!/usr/bin/env python
# ruff: noqa: E501,D401

"""TimeTree REST API helpers for divergence-time queries.

This module provides low-level JSON fetch methods for TimeTree endpoints and a
high-level helper, ``get_timetree_node_ages``, that estimates divergence times
for internal nodes on a ``ToyTree``.
"""

from __future__ import annotations

import hashlib
import json
import sys
import warnings
from collections import defaultdict
from itertools import combinations, product
from numbers import Integral, Real
from pathlib import Path
from typing import Any, Literal, Sequence

import numpy as np
import pandas as pd
from requests import Session

from toytree import ToyTree
from toytree.utils import ToytreeError

from ._transport import JSONServiceClient

URI = "https://timetree.org/api/"
HEADERS = {"User-Agent": "toytree"}

__all__ = [
    "configure_timetree_client",
    "reset_timetree_client",
    "fetch_json_timetree_pairwise",
    "fetch_json_timetree_mrca",
    "get_timetree_node_ages",
    "apply_timetree_node_ages",
]


def _timetree_tree_signature(tree: ToyTree) -> str:
    """Identify indexed topology and tip identities, independent of lengths."""
    nodes = []
    for node in tree:
        identities = []
        if node.is_leaf():
            identities.append(str(node.name))
            for feature in ("ott_id", "ncbi_id"):
                value = getattr(node, feature, None)
                identities.append(None if pd.isna(value) else str(value))
        nodes.append([node.idx, None if node.is_root() else node.up.idx, identities])
    encoded = json.dumps(nodes, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _stamp_timetree_table(tree: ToyTree, table: pd.DataFrame) -> pd.DataFrame:
    """Record versioned correspondence metadata without changing age columns."""
    table.attrs["toytree_timetree"] = {
        "version": 1,
        "tree_signature": _timetree_tree_signature(tree),
        "age_units": "Ma",
    }
    return table


def apply_timetree_node_ages(
    tree: ToyTree,
    ages: pd.DataFrame,
    *,
    inplace: bool = False,
) -> ToyTree:
    """Apply a complete TimeTree age table to an extant-tip tree.

    This is a local operation: it makes no network requests, estimates no
    missing ages, and never adjusts conflicting dates.

    Parameters
    ----------
    tree : ToyTree
        The tree used to retrieve the age table, or a copy with the same indexed
        topology and tip identities. At least two tips are required. The current
        root is treated as the biological root, including when multifurcating;
        this function does not infer rooting. Unary nodes are supported if their
        ages are supplied. Every tip is treated as extant at age zero, regardless
        of its original height. Fossil/heterochronous tip ages are not supported.
    ages : pandas.DataFrame
        Table returned by :func:`get_timetree_node_ages`, optionally reviewed
        and edited. The final `age` column must contain finite, nonnegative real
        numbers in Ma (millions of years). The root age must be positive.
        Unique integer index labels must cover exactly the internal nodes;
        row order is irrelevant. Boolean and string ages/indices are rejected.
        Each parent must be at least as old as every child. Equal dates and
        zero-length branches are allowed. Valid imputed/adjusted values are
        accepted regardless of their original retrieval status.

        Newly retrieved tables carry versioned indexed-topology and tip-identity
        metadata in `attrs["toytree_timetree"]`. Mismatches are rejected. Older
        tables or CSV-restored tables without these attributes are accepted with
        a warning: indices and dates can be checked, but correspondence to the
        original tree cannot be verified. Keep the original tree and metadata
        alongside saved tables; do not remove metadata to bypass a mismatch.
    inplace : bool, default=False
        Return a deep copy by default. If True, modify and return the original
        tree, only after all input validation has succeeded.

    Returns
    -------
    ToyTree
        Tree with tip heights zero, internal heights from `age`, and each
        branch length equal to parent minus child age, in millions of years.
        The root's parent-edge length is zero. Topology, indices, labels, and
        other node metadata are preserved. The age table is never modified;
        retain it separately to preserve raw estimates and provenance.

    Raises
    ------
    ToytreeError
        If inputs, table correspondence, index coverage, or chronology are
        invalid. Validation errors leave the input tree and table unchanged,
        including with `inplace=True`.

    Warns
    -----
    UserWarning
        If the table lacks the metadata needed to verify tree correspondence.

    Examples
    --------
    >>> ages = toytree.otol.get_timetree_node_ages(tree)
    >>> dated = toytree.otol.apply_timetree_node_ages(tree, ages)

    Notes
    -----
    Original branch lengths are replaced, not rescaled. No units are converted.
    This applies published estimates; it is not a clock fit or an uncertainty
    calculation. Resolve missing dates and conflicts explicitly before applying
    a table. Retrieve a new table after topology or node-index changes.
    """
    if not isinstance(tree, ToyTree) or tree.ntips < 2:
        raise ToytreeError("tree must be a ToyTree with at least two tips.")
    if not isinstance(inplace, bool):
        raise ToytreeError("inplace must be a bool.")
    if not isinstance(ages, pd.DataFrame) or list(ages.columns).count("age") != 1:
        raise ToytreeError("ages must be a DataFrame with exactly one 'age' column.")
    if not ages.index.is_unique or any(
        isinstance(idx, (bool, np.bool_)) or not isinstance(idx, Integral)
        for idx in ages.index
    ):
        raise ToytreeError("Age rows require unique integer internal-node indices.")
    expected = set(range(tree.ntips, tree.nnodes))
    observed = set(ages.index)
    if observed != expected:
        raise ToytreeError(
            f"Age indices do not match this tree: missing {sorted(expected - observed)}, "
            f"extra {sorted(observed - expected)}. Supply all internal ages, including "
            "the root; retrieve a new table if the topology changed."
        )

    metadata = ages.attrs.get("toytree_timetree")
    if "toytree_timetree" in ages.attrs:
        if (
            not isinstance(metadata, dict)
            or metadata.get("version") != 1
            or metadata.get("age_units") != "Ma"
            or not isinstance(metadata.get("tree_signature"), str)
        ):
            raise ToytreeError(
                "Invalid or unsupported TimeTree table metadata; retrieve a new table."
            )
        if metadata["tree_signature"] != _timetree_tree_signature(tree):
            raise ToytreeError(
                "Age table does not match this tree's indexed topology or tip identities. "
                "Use the original tree or retrieve a new table."
            )

    heights = {idx: 0.0 for idx in range(tree.ntips)}
    invalid = []
    for idx, value in ages["age"].items():
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
            invalid.append(int(idx))
            continue
        try:
            height = float(value)
        except (ValueError, OverflowError):
            invalid.append(int(idx))
            continue
        if not np.isfinite(height) or height < 0:
            invalid.append(int(idx))
        else:
            heights[int(idx)] = height
    if invalid:
        raise ToytreeError(
            f"Invalid or missing ages at nodes {sorted(invalid)}. "
            "Resolve missing estimates and supply finite nonnegative numeric ages."
        )
    if heights[tree.treenode.idx] <= 0:
        raise ToytreeError(f"Root node {tree.treenode.idx} must have a positive age.")
    conflicts = [
        (node.up.idx, node.idx)
        for node in tree
        if not node.is_root() and heights[node.up.idx] < heights[node.idx]
    ]
    if conflicts:
        raise ToytreeError(
            f"Parent ages are younger than child ages at edges {conflicts}. "
            "Resolve chronology conflicts before applying the table."
        )
    if metadata is None:
        warnings.warn(
            "Age table lacks tree-identity metadata; original topology correspondence "
            "cannot be verified. Confirm that these indices refer to the original tree.",
            UserWarning,
            stacklevel=2,
        )
    result = tree.mod.edges_set_node_heights(heights, inplace=inplace)
    result.treenode._dist = 0.0
    return result


class _TimeTreeClient(JSONServiceClient):
    """Private TimeTree client for transport, retries, and cache."""

    def __init__(
        self,
        base_url: str = URI,
        timeout: float = 20.0,
        max_retries: int = 4,
        backoff_factor: float = 0.5,
        cache: bool = True,
        cache_dir: str | Path | None = None,
        cache_ttl: float | None = 7 * 24 * 60 * 60,
        session: Session | None = None,
    ) -> None:
        super().__init__(
            base_url=base_url,
            timeout=timeout,
            max_retries=max_retries,
            backoff_factor=backoff_factor,
            cache=cache,
            cache_dir=cache_dir,
            cache_ttl=cache_ttl,
            session=session,
        )

    service_name = "timetree"
    default_headers = HEADERS

    def _request_json(
        self,
        endpoint: str,
        use_cache: bool = True,
        cache_namespace: str = "json",
    ) -> dict[str, Any]:
        """GET endpoint and return parsed JSON payload."""
        return super()._request_json(
            endpoint,
            method="GET",
            use_cache=use_cache,
            cache_namespace=cache_namespace,
        )

    @classmethod
    def _coerce_ncbi_ids(cls, ncbi_ids: Sequence[int], min_items: int = 2) -> list[int]:
        """Return ordered unique NCBI IDs validated as positive integers."""
        seen: set[int] = set()
        out: list[int] = []
        for raw in ncbi_ids:
            val = cls._coerce_ncbi_id(raw, "NCBI ID")
            if val in seen:
                continue
            seen.add(val)
            out.append(val)
        if len(out) < min_items:
            raise ToytreeError(
                f"at least {min_items} unique NCBI IDs are required, got {len(out)}."
            )
        return out

    def fetch_json_timetree_pairwise(
        self,
        taxon_a_id: int,
        taxon_b_id: int,
        endpoint: Literal["summaryjson", "json"] = "summaryjson",
    ) -> dict[str, Any]:
        """Fetch raw pairwise TimeTree response."""
        a_id, b_id = self._coerce_ncbi_ids([taxon_a_id, taxon_b_id], min_items=2)
        path = f"pairwise/{a_id}/{b_id}/{endpoint}"
        return self._request_json(path, use_cache=True, cache_namespace="pairwise")

    def fetch_json_timetree_mrca(
        self,
        ncbi_ids: Sequence[int],
        endpoint: Literal["json", "summaryjson"] = "json",
    ) -> dict[str, Any]:
        """Fetch raw TimeTree MRCA response for a set of NCBI IDs."""
        ids = self._coerce_ncbi_ids(ncbi_ids, min_items=2)
        query = "+".join(str(i) for i in ids)
        path = f"mrca/id/{query}/{endpoint}"
        return self._request_json(path, use_cache=True, cache_namespace="mrca")

    @staticmethod
    def _as_float(value: Any) -> float:
        """Return a finite numeric response field, otherwise NaN."""
        if value is None or isinstance(value, (bool, np.bool_)):
            return float("nan")
        try:
            result = float(value)
        except (TypeError, ValueError, OverflowError):
            return float("nan")
        return result if np.isfinite(result) else float("nan")

    @staticmethod
    def _as_int(value: Any) -> int | pd.NA:
        """Return value cast to int or pandas.NA if conversion fails."""
        if value is None or pd.isna(value):
            return pd.NA
        try:
            return int(value)
        except Exception:
            return pd.NA

    def _extract_age_data(
        self,
        payload: dict[str, Any],
        age_source: Literal["adjusted", "precomputed"] = "adjusted",
    ) -> dict[str, Any]:
        """Return standardized age/metadata fields from a TimeTree payload."""
        studies = payload.get("studies", {})
        if not isinstance(studies, dict):
            studies = {}

        def first(*values: Any) -> Any:
            return next(
                (value for value in values if value is not None and not pd.isna(value)),
                None,
            )

        precomputed = self._as_float(
            first(
                payload.get("precomputed_age"),
                payload.get("sum_median_time"),
                studies.get("precomputed_age"),
                studies.get("sum_median_time"),
            )
        )
        adjusted = self._as_float(
            first(payload.get("adjusted_age"), studies.get("adjusted_age"))
        )
        preferred = adjusted if age_source == "adjusted" else precomputed
        fallback = precomputed if age_source == "adjusted" else adjusted
        if pd.isna(preferred) or preferred <= 0:
            age = fallback if not pd.isna(fallback) and fallback > 0 else float("nan")
            selected_source = "precomputed" if age_source == "adjusted" else "adjusted"
        else:
            age = preferred
            selected_source = age_source
        if pd.isna(age):
            selected_source = "missing"
        return {
            "age": age,
            "precomputed_age": precomputed,
            "adjusted_age": adjusted,
            "age_source": selected_source,
            "ci_low": self._as_float(
                first(
                    payload.get("precomputed_ci_low"), studies.get("precomputed_ci_low")
                )
            ),
            "ci_high": self._as_float(
                first(
                    payload.get("precomputed_ci_high"),
                    studies.get("precomputed_ci_high"),
                )
            ),
            "all_total": self._as_int(
                first(payload.get("all_total"), studies.get("all_total"))
            ),
            "taxon_id": self._as_int(
                first(payload.get("taxon_id"), studies.get("taxon_id"))
            ),
            "mrca_ttid": self._as_int(
                first(payload.get("mrca_ttid"), studies.get("mrca_ttid"))
            ),
        }

    @staticmethod
    def _coerce_ncbi_id(value: Any, context: str) -> int:
        """Return one positive integer NCBI ID or raise ToytreeError."""
        if isinstance(value, (bool, np.bool_)) or (
            isinstance(value, Real)
            and not isinstance(value, Integral)
            and (not np.isfinite(value) or not float(value).is_integer())
        ):
            raise ToytreeError(
                f"{context} has invalid ncbi_id: {value!r}; expected a positive integer."
            )
        if value is None or pd.isna(value):
            raise ToytreeError(f"{context} has missing ncbi_id.")
        try:
            ncbi_id = int(value)
        except Exception as exc:
            raise ToytreeError(f"{context} has invalid ncbi_id: {value!r}") from exc
        if ncbi_id <= 0:
            raise ToytreeError(f"{context} has non-positive ncbi_id: {ncbi_id!r}")
        return ncbi_id

    def _get_tree_ncbi_map(self, tree: ToyTree) -> dict[int, int]:
        """Return {node_idx: ncbi_id} parsed from tree feature data."""
        if "ncbi_id" not in tree.features:
            raise ToytreeError(
                "tree is missing required 'ncbi_id' feature. "
                "Provide this feature on nodes before calling this method."
            )
        series = tree.get_node_data("ncbi_id")
        out: dict[int, int] = {}
        for nidx, value in enumerate(series.tolist()):
            if value is None or pd.isna(value):
                continue
            out[nidx] = self._coerce_ncbi_id(value, f"node idx {nidx}")
        return out

    def _coerce_override_series(
        self,
        tree: ToyTree,
        data: pd.Series | None,
    ) -> dict[int, int]:
        """Return call-scoped override mapping from Series indexed by node idx."""
        if data is None:
            return {}
        if not isinstance(data, pd.Series):
            raise ToytreeError("data must be a pandas Series indexed by node idx.")
        if data.index.has_duplicates:
            raise ToytreeError("data Series index contains duplicate node idx values.")

        out: dict[int, int] = {}
        for raw_idx, value in data.items():
            if isinstance(raw_idx, (bool, np.bool_)) or not isinstance(
                raw_idx, Integral
            ):
                raise ToytreeError(
                    f"data Series index must contain integer node idx labels, got {raw_idx!r}."
                )
            nidx = int(raw_idx)
            if nidx < 0 or nidx >= tree.nnodes:
                raise ToytreeError(
                    f"data Series index contains out-of-range node idx: {nidx!r}."
                )
            if value is None or pd.isna(value):
                continue
            out[nidx] = self._coerce_ncbi_id(value, f"override node idx {nidx}")
        return out

    def _get_node_ncbi_map(
        self,
        tree: ToyTree,
        data: pd.Series | None,
    ) -> dict[int, int]:
        """Return merged node map, with data overrides replacing tree feature values."""
        node_to_ncbi = self._get_tree_ncbi_map(tree)
        overrides = self._coerce_override_series(tree, data)
        node_to_ncbi.update(overrides)
        return node_to_ncbi

    def _get_child_candidate_ids(
        self,
        child,
        node_to_ncbi: dict[int, int],
        limit: int,
    ) -> list[int]:
        """Return ordered candidate IDs for one child clade.

        If the child node itself has an ID it is used exclusively; descendant
        sampling is skipped for that child.
        """
        if child.idx in node_to_ncbi:
            return [node_to_ncbi[child.idx]]

        seen: set[int] = set()
        out: list[int] = []
        # levelorder traversal gives nearest descendants first.
        for desc in child.iter_descendants("levelorder"):
            ncbi_id = node_to_ncbi.get(desc.idx)
            if ncbi_id is None or ncbi_id in seen:
                continue
            seen.add(ncbi_id)
            out.append(ncbi_id)
            if len(out) >= max(1, int(limit)):
                break
        return out

    @staticmethod
    def _build_pair_candidates(
        child_groups: list[list[int]],
        max_pairs: int,
    ) -> list[tuple[int, int]]:
        """Return deterministic cross-child pair candidates capped at max_pairs."""
        queues: list[list[tuple[int, int]]] = []
        seen: set[tuple[int, int]] = set()
        for i, j in combinations(range(len(child_groups)), 2):
            queue: list[tuple[int, int]] = []
            for left, right in product(child_groups[i], child_groups[j]):
                if left == right:
                    continue
                pair = (left, right) if left < right else (right, left)
                if pair in seen:
                    continue
                seen.add(pair)
                queue.append(pair)
            if queue:
                queues.append(queue)
        out: list[tuple[int, int]] = []
        offset = 0
        while queues and len(out) < max_pairs:
            remaining = []
            for queue in queues:
                if offset < len(queue):
                    out.append(queue[offset])
                    if len(out) >= max_pairs:
                        break
                if offset + 1 < len(queue):
                    remaining.append(queue)
            queues = remaining
            offset += 1
        return out

    def _query_pairwise_node(
        self,
        node_idx: int,
        child_groups: list[list[int]],
        max_pairs: int,
        age_source: Literal["adjusted", "precomputed"],
        on_error: Literal["raise", "warn", "ignore"],
    ) -> dict[str, Any]:
        """Query pairwise endpoint for one node and return standardized row."""
        row = {
            "node_idx": node_idx,
            "endpoint": "pairwise",
            "query_ncbi_ids": tuple(),
            "n_query_ids": 0,
            "age": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "all_total": pd.NA,
            "taxon_id": pd.NA,
            "mrca_ttid": pd.NA,
            "status": "unresolved",
            "reason": "insufficient_child_ids",
            "n_pairs_attempted": 0,
            "n_pairs_success": 0,
            "query_pairs_used": tuple(),
            "pairwise_ages": tuple(),
            "precomputed_age": float("nan"),
            "adjusted_age": float("nan"),
            "age_source": "missing",
        }

        if len(child_groups) < 2:
            return row

        pairs = self._build_pair_candidates(child_groups, max_pairs=max_pairs)
        if not pairs:
            return row
        row["query_ncbi_ids"] = pairs[0]
        row["n_query_ids"] = 2

        success_pairs: list[tuple[int, int]] = []
        success_ages: list[float] = []
        success_sources: list[str] = []
        success_lows: list[float] = []
        success_highs: list[float] = []
        success_all_total: list[int] = []
        success_precomputed: list[float] = []
        success_adjusted: list[float] = []

        for pair in pairs[:max_pairs]:
            row["n_pairs_attempted"] += 1
            try:
                payload = self.fetch_json_timetree_pairwise(
                    pair[0],
                    pair[1],
                    endpoint="summaryjson",
                )
                parsed = self._extract_age_data(payload, age_source=age_source)
                age = parsed["age"]
                if pd.isna(age):
                    continue

                success_pairs.append(pair)
                success_ages.append(float(age))
                success_sources.append(parsed["age_source"])
                if not pd.isna(parsed["ci_low"]):
                    success_lows.append(float(parsed["ci_low"]))
                if not pd.isna(parsed["ci_high"]):
                    success_highs.append(float(parsed["ci_high"]))
                if parsed["all_total"] is not pd.NA:
                    success_all_total.append(int(parsed["all_total"]))
                if not pd.isna(parsed["precomputed_age"]):
                    success_precomputed.append(float(parsed["precomputed_age"]))
                if not pd.isna(parsed["adjusted_age"]):
                    success_adjusted.append(float(parsed["adjusted_age"]))
            except Exception as exc:
                if on_error == "raise":
                    raise
                row["status"] = "error"
                row["reason"] = str(exc)
                continue

        if not success_ages:
            if row["status"] != "error":
                row["reason"] = "missing_age"
            return row

        row["status"] = "ok"
        row["reason"] = "ok"
        row["n_pairs_success"] = len(success_ages)
        row["query_pairs_used"] = tuple(success_pairs)
        row["pairwise_ages"] = tuple(success_ages)
        row["age"] = float(np.median(np.asarray(success_ages, dtype=float)))
        row["age_source"] = (
            success_sources[0] if len(set(success_sources)) == 1 else "mixed"
        )
        row["pairwise_age_sources"] = tuple(success_sources)
        if success_precomputed:
            row["precomputed_age"] = float(np.median(success_precomputed))
        if success_adjusted:
            row["adjusted_age"] = float(np.median(success_adjusted))
        if success_lows:
            row["ci_low"] = float(np.min(np.asarray(success_lows, dtype=float)))
        if success_highs:
            row["ci_high"] = float(np.max(np.asarray(success_highs, dtype=float)))
        if success_all_total:
            row["all_total"] = int(np.sum(np.asarray(success_all_total, dtype=int)))
        return row

    def _query_mrca_node(
        self,
        node_idx: int,
        child_groups: list[list[int]],
        age_source: Literal["adjusted", "precomputed"],
        on_error: Literal["raise", "warn", "ignore"],
    ) -> dict[str, Any]:
        """Query MRCA endpoint for one node and return standardized row."""
        query_ids: list[int] = []
        for group in child_groups:
            if not group:
                continue
            query_ids.append(group[0])
        query_ids = list(dict.fromkeys(query_ids))

        row = {
            "node_idx": node_idx,
            "endpoint": "mrca",
            "query_ncbi_ids": tuple(query_ids),
            "n_query_ids": len(query_ids),
            "age": float("nan"),
            "ci_low": float("nan"),
            "ci_high": float("nan"),
            "all_total": pd.NA,
            "taxon_id": pd.NA,
            "mrca_ttid": pd.NA,
            "status": "unresolved",
            "reason": "insufficient_child_ids",
            "n_pairs_attempted": 0,
            "n_pairs_success": 0,
            "query_pairs_used": tuple(),
            "pairwise_ages": tuple(),
            "precomputed_age": float("nan"),
            "adjusted_age": float("nan"),
            "age_source": "missing",
        }

        if len(query_ids) < 2:
            return row

        try:
            payload = self.fetch_json_timetree_mrca(query_ids, endpoint="json")
            parsed = self._extract_age_data(payload, age_source=age_source)
            row.update(parsed)
            if pd.isna(row["age"]):
                row["reason"] = "missing_age"
            else:
                row["status"] = "ok"
                row["reason"] = "ok"
        except Exception as exc:
            if on_error == "raise":
                raise
            row["status"] = "error"
            row["reason"] = str(exc)
        return row

    @staticmethod
    def _is_imputed_method(value: Any) -> bool:
        """Return True when an age_set_method indicates imputation."""
        return str(value).startswith("imputed")

    def _initialize_age_columns(self, table: pd.DataFrame) -> None:
        """Initialize age provenance columns from raw retrieval output."""
        table["age_raw"] = table["age"]
        is_calibrated = table["status"].eq("ok") & table["age"].notna()
        table["age_set_method"] = np.where(is_calibrated, "calibrated", "unresolved")

    def _resolve_conflicting_ages(
        self,
        tree: ToyTree,
        table: pd.DataFrame,
        atol: float = 1e-9,
        eps: float = 1e-6,
    ) -> None:
        """Clip descendant ages so they do not exceed their parent ages.

        If a calibrated descendant conflicts with its parent, this method first
        tries to clip within descendant CI bounds when possible. Otherwise it
        applies a deterministic forced clip just below the parent age.
        """
        for parent in tree.treenode.traverse("levelorder"):
            if parent.is_leaf() or parent.idx not in table.index:
                continue
            parent_age = self._as_float(table.at[parent.idx, "age"])
            if pd.isna(parent_age):
                continue
            for child in parent.children:
                if child.is_leaf() or child.idx not in table.index:
                    continue
                child_age = self._as_float(table.at[child.idx, "age"])
                if pd.isna(child_age):
                    continue
                if child_age <= parent_age + atol:
                    continue

                # Deterministic target is strictly below parent to avoid ties.
                max_below_parent = max(0.0, parent_age - eps)
                method = table.at[child.idx, "age_set_method"]

                # CI clipping is used only for calibrated nodes with at least one
                # finite CI bound and a feasible overlap below the parent age.
                ci_low = self._as_float(table.at[child.idx, "ci_low"])
                ci_high = self._as_float(table.at[child.idx, "ci_high"])
                ci_present = (not pd.isna(ci_low)) or (not pd.isna(ci_high))
                candidate = max_below_parent
                if not pd.isna(ci_high):
                    candidate = min(candidate, ci_high)
                ci_feasible = ci_present and (
                    pd.isna(ci_low) or (candidate + atol >= ci_low)
                )
                if self._is_imputed_method(method):
                    ci_feasible = False

                if ci_feasible:
                    table.at[child.idx, "age"] = max(0.0, candidate)
                    table.at[child.idx, "age_set_method"] = "calibrated_ci_clipped"
                else:
                    table.at[child.idx, "age"] = max_below_parent
                    if self._is_imputed_method(method):
                        table.at[child.idx, "age_set_method"] = "imputed_forced_clip"
                    else:
                        table.at[child.idx, "age_set_method"] = "calibrated_forced_clip"

    def _find_conflicting_ages(
        self,
        tree: ToyTree,
        table: pd.DataFrame,
        atol: float = 1e-9,
    ) -> list[tuple[int, int]]:
        """Return ``(parent_idx, child_idx)`` pairs with reversed ages."""
        conflicts: list[tuple[int, int]] = []
        for parent in tree.treenode.traverse("levelorder"):
            if parent.is_leaf() or parent.idx not in table.index:
                continue
            parent_age = self._as_float(table.at[parent.idx, "age"])
            if pd.isna(parent_age):
                continue
            for child in parent.children:
                if child.is_leaf() or child.idx not in table.index:
                    continue
                child_age = self._as_float(table.at[child.idx, "age"])
                if not pd.isna(child_age) and child_age > parent_age + atol:
                    conflicts.append((parent.idx, child.idx))
        return conflicts

    def _impute_missing_internal_ages(self, tree: ToyTree, table: pd.DataFrame) -> None:
        """Interpolate unresolved ages only between observed time anchors."""
        if table.empty:
            return

        candidates: dict[int, list[float]] = defaultdict(list)
        for tip in tree[: tree.ntips]:
            chain = []
            node = tip
            while node is not None:
                chain.append(node)
                node = node.up
            chain.reverse()  # root -> ... -> tip

            chain_ages: list[float] = []
            for node in chain:
                if node.is_leaf():
                    chain_ages.append(0.0)
                else:
                    chain_ages.append(self._as_float(table.at[node.idx, "age"]))

            anchor_pos = [i for i, age in enumerate(chain_ages) if not pd.isna(age)]
            for left_pos, right_pos in zip(anchor_pos[:-1], anchor_pos[1:]):
                if right_pos - left_pos <= 1:
                    continue
                left_age = float(chain_ages[left_pos])
                right_age = float(chain_ages[right_pos])
                edge_count = right_pos - left_pos
                step = (left_age - right_age) / edge_count
                for pos in range(left_pos + 1, right_pos):
                    node = chain[pos]
                    if node.is_leaf():
                        continue
                    if not pd.isna(table.at[node.idx, "age"]):
                        continue
                    interp = left_age - ((pos - left_pos) * step)
                    candidates[node.idx].append(max(0.0, float(interp)))

        for nidx, values in candidates.items():
            if not values or not pd.isna(table.at[nidx, "age"]):
                continue
            table.at[nidx, "age"] = float(np.median(np.asarray(values, dtype=float)))
            table.at[nidx, "age_set_method"] = "imputed_edge_count"

    def get_timetree_node_ages(
        self,
        tree: ToyTree,
        endpoint: Literal["mrca", "pairwise"] = "pairwise",
        data: pd.Series | None = None,
        max_pairs: int = 3,
        age_source: Literal["adjusted", "precomputed"] = "adjusted",
        on_conflict: Literal["warn", "adjust", "raise"] = "warn",
        impute_missing: bool = False,
        on_error: Literal["warn", "raise", "ignore"] = "warn",
    ) -> pd.DataFrame:
        """Return TimeTree ages for internal nodes of a tree.

        Parameters
        ----------
        tree : ToyTree
            A tree with ``ncbi_id`` stored as node data.
        endpoint : {"pairwise", "mrca"}, default="pairwise"
            Strategy used for each internal node:
            - ``"pairwise"`` queries one or more pairwise combinations across
              child clades and combines successful age estimates.
            - ``"mrca"`` queries one MRCA request using one representative ID
              per child clade.
        data : pandas.Series or None, default=None
            Optional override mapping from node idx (Series index) to NCBI ID
            (Series values). These overrides are used for this call only and
            do not mutate tree features.
        max_pairs : int, default=3
            Maximum number of pairwise queries attempted per internal node when
            ``endpoint="pairwise"``.
        age_source : {"adjusted", "precomputed"}, default="adjusted"
            Preferred TimeTree estimate. Adjusted ages are recommended because
            TimeTree computes them to reconcile chronology across its tree.
            The alternative value is retained and used only as a fallback.
        on_conflict : {"warn", "adjust", "raise"}, default="warn"
            Behavior when independently retrieved child and parent ages are
            chronologically inconsistent. ``"warn"`` preserves the reported
            estimates, ``"adjust"`` deterministically clips child ages, and
            ``"raise"`` stops without returning a table.
        impute_missing : bool, default=False
            If True, interpolate missing internal ages only when they lie
            between observed descendant and ancestor anchors. Missing roots
            and nodes outside observed anchors remain missing.
        on_error : {"warn", "raise", "ignore"}, default="warn"
            Behavior when a TimeTree request fails. ``"raise"`` preserves the
            transport exception. Other modes record an error row; ``"warn"``
            also prints a summary after all nodes have been attempted.

        Returns
        -------
        pandas.DataFrame
            DataFrame indexed by internal-node idx labels with columns:
            ``age``, ``precomputed_age``, ``adjusted_age``, ``age_source``,
            ``age_raw``, ``age_set_method``, ``ci_low``, ``ci_high``,
            ``status``, ``reason``,
            ``endpoint``, ``query_ncbi_ids``, ``n_query_ids``,
            ``all_total``, ``taxon_id``, ``mrca_ttid``,
            ``n_pairs_attempted``, ``n_pairs_success``,
            ``query_pairs_used``, ``pairwise_ages``, and ``pairwise_age_sources``.
            Rows preserve TimeTree provenance and the original input-tree node
            order. Ages are not altered or imputed by default.

        Raises
        ------
        ToytreeError
            If inputs are malformed or node ``ncbi_id`` values are invalid.
        """
        if not isinstance(tree, ToyTree):
            raise ToytreeError("tree must be a ToyTree instance.")
        if endpoint not in ("mrca", "pairwise"):
            raise ToytreeError(f"invalid endpoint option: {endpoint!r}")
        if (
            isinstance(max_pairs, (bool, np.bool_))
            or not isinstance(max_pairs, Integral)
            or max_pairs < 1
        ):
            raise ToytreeError("max_pairs must be a positive integer.")
        if age_source not in ("adjusted", "precomputed"):
            raise ToytreeError(f"invalid age_source option: {age_source!r}")
        if on_conflict not in ("warn", "adjust", "raise"):
            raise ToytreeError(f"invalid on_conflict option: {on_conflict!r}")
        if on_error not in ("warn", "raise", "ignore"):
            raise ToytreeError(f"invalid on_error option: {on_error!r}")
        node_to_ncbi = self._get_node_ncbi_map(tree, data)

        rows: list[dict[str, Any]] = []
        for node in tree[tree.ntips :]:
            child_groups: list[list[int]] = []
            for child in node.children:
                cands = self._get_child_candidate_ids(
                    child=child,
                    node_to_ncbi=node_to_ncbi,
                    limit=max_pairs,
                )
                if cands:
                    child_groups.append(cands)
            if endpoint == "mrca":
                row = self._query_mrca_node(
                    node_idx=node.idx,
                    child_groups=child_groups,
                    age_source=age_source,
                    on_error=on_error,
                )
            else:
                row = self._query_pairwise_node(
                    node_idx=node.idx,
                    child_groups=child_groups,
                    max_pairs=max_pairs,
                    age_source=age_source,
                    on_error=on_error,
                )
            rows.append(row)

        table = pd.DataFrame(rows)
        if table.empty:
            empty = pd.DataFrame(
                columns=[
                    "age",
                    "precomputed_age",
                    "adjusted_age",
                    "age_source",
                    "age_raw",
                    "age_set_method",
                    "ci_low",
                    "ci_high",
                    "status",
                    "reason",
                    "endpoint",
                    "query_ncbi_ids",
                    "n_query_ids",
                    "all_total",
                    "taxon_id",
                    "mrca_ttid",
                    "n_pairs_attempted",
                    "n_pairs_success",
                    "query_pairs_used",
                    "pairwise_ages",
                    "pairwise_age_sources",
                ]
            )
            return _stamp_timetree_table(tree, empty)

        table = table.set_index("node_idx")
        if "pairwise_age_sources" not in table:
            table["pairwise_age_sources"] = [tuple()] * len(table)
        else:
            table["pairwise_age_sources"] = table["pairwise_age_sources"].map(
                lambda value: value if isinstance(value, tuple) else tuple()
            )
        self._initialize_age_columns(table)
        conflicts = self._find_conflicting_ages(tree, table)
        if conflicts and on_conflict == "raise":
            raise ToytreeError(
                f"TimeTree ages contain {len(conflicts)} parent-child conflicts."
            )
        if conflicts and on_conflict == "adjust":
            self._resolve_conflicting_ages(tree=tree, table=table)
        elif conflicts:
            for _, child_idx in conflicts:
                table.at[child_idx, "age_set_method"] = "calibrated_conflict_preserved"
            print(
                f"WARNING: preserving {len(conflicts)} conflicting TimeTree "
                "parent-child age estimates.",
                file=sys.stderr,
            )
        if impute_missing:
            self._impute_missing_internal_ages(tree=tree, table=table)
            if on_conflict == "adjust":
                self._resolve_conflicting_ages(tree=tree, table=table)
            else:
                new_conflicts = set(self._find_conflicting_ages(tree, table)) - set(
                    conflicts
                )
                if new_conflicts and on_conflict == "raise":
                    raise ToytreeError(
                        f"TimeTree ages contain {len(new_conflicts)} parent-child conflicts after imputation."
                    )
                if new_conflicts and on_conflict == "warn":
                    print(
                        f"WARNING: preserving {len(new_conflicts)} TimeTree parent-child age conflicts after imputation.",
                        file=sys.stderr,
                    )
        n_non_ok = int((table["status"] != "ok").sum())
        if n_non_ok and on_error == "warn":
            n_unresolved = int((table["status"] == "unresolved").sum())
            n_error = int((table["status"] == "error").sum())
            print(
                "TimeTree node-age retrieval completed with non-ok nodes: "
                f"{n_non_ok} total ({n_unresolved} unresolved, {n_error} errors).",
                file=sys.stderr,
            )
        return _stamp_timetree_table(tree, table)


_DEFAULT_CLIENT: _TimeTreeClient | None = None


def _get_default_client() -> _TimeTreeClient:
    """Return module-level default TimeTree client, lazily initialized."""
    global _DEFAULT_CLIENT
    if _DEFAULT_CLIENT is None:
        _DEFAULT_CLIENT = _TimeTreeClient()
    return _DEFAULT_CLIENT


def configure_timetree_client(
    base_url: str = URI,
    timeout: float = 20.0,
    max_retries: int = 4,
    backoff_factor: float = 0.5,
    cache: bool = True,
    cache_dir: str | Path | None = None,
    cache_ttl: float | None = 7 * 24 * 60 * 60,
    session: Session | None = None,
) -> None:
    """Configure the module-level TimeTree client.

    Parameters
    ----------
    base_url : str, default="https://timetree.org/api/"
        Base URL for TimeTree requests.
    timeout : float, default=20.0
        Request timeout in seconds.
    max_retries : int, default=4
        Number of retry attempts for transient request failures.
    backoff_factor : float, default=0.5
        Retry backoff factor.
    cache : bool, default=True
        If True, enable local on-disk response caching.
    cache_dir : str | pathlib.Path | None, default=None
        Optional cache directory override.
    cache_ttl : float or None, default=604800
        Maximum cache age in seconds, or ``None`` for no expiry.
    session : requests.Session | None, default=None
        Optional preconfigured session.

    Returns
    -------
    None

    Raises
    ------
    ToytreeError
        Not raised directly by this function.
    """
    global _DEFAULT_CLIENT
    if _DEFAULT_CLIENT is not None:
        _DEFAULT_CLIENT.close()
    _DEFAULT_CLIENT = _TimeTreeClient(
        base_url=base_url,
        timeout=timeout,
        max_retries=max_retries,
        backoff_factor=backoff_factor,
        cache=cache,
        cache_dir=cache_dir,
        cache_ttl=cache_ttl,
        session=session,
    )


def reset_timetree_client() -> None:
    """Close and discard the configured module-level TimeTree client.

    Returns
    -------
    None
        The next public TimeTree request lazily creates a client with default
        transport and cache settings.

    Notes
    -----
    A requests session created internally by ToyTree is closed. A session
    supplied by the caller to :func:`configure_timetree_client` remains owned
    by the caller and is not closed.
    """
    global _DEFAULT_CLIENT
    if _DEFAULT_CLIENT is not None:
        _DEFAULT_CLIENT.close()
    _DEFAULT_CLIENT = None


def fetch_json_timetree_pairwise(
    taxon_a_id: int,
    taxon_b_id: int,
    endpoint: Literal["summaryjson", "json"] = "summaryjson",
) -> dict[str, Any]:
    """Fetch raw pairwise JSON from TimeTree.

    Parameters
    ----------
    taxon_a_id : int
        NCBI identifier for the first taxon.
    taxon_b_id : int
        NCBI identifier for the second taxon.
    endpoint : {"summaryjson", "json"}, default="summaryjson"
        Pairwise endpoint variant.

    Returns
    -------
    dict[str, Any]
        Raw JSON response payload from TimeTree.

    Raises
    ------
    ToytreeError
        If IDs are invalid or the request fails.
    """
    return _get_default_client().fetch_json_timetree_pairwise(
        taxon_a_id=taxon_a_id,
        taxon_b_id=taxon_b_id,
        endpoint=endpoint,
    )


def fetch_json_timetree_mrca(
    ncbi_ids: Sequence[int],
    endpoint: Literal["json", "summaryjson"] = "json",
) -> dict[str, Any]:
    """Fetch raw MRCA JSON from TimeTree.

    Parameters
    ----------
    ncbi_ids : Sequence[int]
        NCBI identifiers defining the MRCA query set.
    endpoint : {"json", "summaryjson"}, default="json"
        MRCA endpoint variant.

    Returns
    -------
    dict[str, Any]
        Raw JSON response payload from TimeTree.

    Raises
    ------
    ToytreeError
        If IDs are invalid or the request fails.
    """
    return _get_default_client().fetch_json_timetree_mrca(
        ncbi_ids=ncbi_ids,
        endpoint=endpoint,
    )


def get_timetree_node_ages(
    tree: ToyTree,
    endpoint: Literal["mrca", "pairwise"] = "pairwise",
    data: pd.Series | None = None,
    max_pairs: int = 3,
    age_source: Literal["adjusted", "precomputed"] = "adjusted",
    on_conflict: Literal["warn", "adjust", "raise"] = "warn",
    impute_missing: bool = False,
    on_error: Literal["warn", "raise", "ignore"] = "warn",
) -> pd.DataFrame:
    """Retrieve TimeTree divergence ages and provenance for internal nodes.

    This annotates branching events using an external synthesis of published
    dates; it does not fit a molecular clock or mutate the input tree.
    Ages and confidence bounds are in millions of years before present (Ma).

    Parameters
    ----------
    tree : ToyTree
        Rooted tree with "ncbi_id" node data (positive NCBI taxonomy IDs,
        not OTT IDs). Missing IDs are allowed. A child node's own ID is
        preferred; otherwise breadth-first descendants supply candidates.
        Remove unary lineage nodes before querying if only sampled branching
        events are needed: a unary node has no cross-child comparison.
    endpoint : {"pairwise", "mrca"}, default="pairwise"
        "pairwise" queries deterministic cross-child pairs, taking the median
        of successful ages. "mrca" makes one request per eligible node using
        the first representative from each available child clade. Neither
        strategy guarantees that the queried TimeTree MRCA equals a focal
        clade when the input topology disagrees with TimeTree.
    data : pandas.Series or None, default=None
        Call-specific overrides indexed by current integer node indices.
        The tree must already have an "ncbi_id" feature. Missing Series
        values are ignored, so they do not clear existing IDs. Tree features
        and the supplied Series are not mutated.
    max_pairs : int, default=3
        Positive integer bounding attempted pairs per node (failures count).
        Child-clade pairs are visited round-robin, not randomly sampled.
        For "mrca", it limits descendant candidate collection; only the first
        candidate per child is used. More pairs are not independent replicates.
    age_source : {"adjusted", "precomputed"}, default="adjusted"
        Preferred field; a missing, nonfinite, or nonpositive value falls back
        to the alternative finite positive estimate. Original finite fields
        are retained. "age_source" records the actual source, or "mixed" if
        successful pairs used different sources. "pairwise_age_sources"
        records the source for each successful pair in corresponding order.
    on_conflict : {"warn", "adjust", "raise"}, default="warn"
        "warn" preserves reported ages and prints adjacent parent-child
        conflicts to stderr. "raise" rejects detected conflicts. "adjust"
        clips children below parents, within reported CI bounds when feasible,
        otherwise by a forced clip. This is deterministic reconciliation,
        not a statistical re-estimation. Equal ages are allowed. Missing
        intermediate nodes can hide conflicts between more distant ancestors.
    impute_missing : bool, default=False
        If True, interpolate missing ages using equal spacing along paths
        between known ages, with extant tips treated as age zero. Multiple
        path estimates are combined by their median. No missing root age is
        extrapolated. Retrieval status remains unchanged; age_set_method
        identifies imputation. Revalidate all edges after imputation.
    on_error : {"warn", "raise", "ignore"}, default="warn"
        "raise" stops on a request exception; it does not reject a successful
        response lacking an age. "warn" prints a summary of final non-ok rows;
        "ignore" suppresses that summary. Partial pairwise success yields an
        ok row even if another attempted pair failed.

    Returns
    -------
    pandas.DataFrame
        One row per internal node, indexed by the input tree's node_idx.
        "age" is the value after any requested adjustment/imputation;
        "age_raw" is the aggregated value before those operations.
        "precomputed_age" and "adjusted_age" retain source estimates (medians
        across successful pairs), while "status", "reason", and
        "age_set_method" distinguish retrieval from subsequent modification.

        "query_pairs_used" and "pairwise_ages" record successful comparisons;
        "pairwise_age_sources" records the actual source used for each success.
        "age_source" is the common selected source, or "mixed" when successful
        pairs used different sources; it is not merely the requested preference.
        n_pairs_attempted and n_pairs_success count attempts and successes.
        Pairwise ci_low/ci_high span the minimum lower and maximum upper
        reported limits, not a newly estimated confidence interval.
        all_total sums reported study counts across pairs and may double-count
        studies. taxon_id and mrca_ttid are populated when the MRCA response
        supplies them. query_ncbi_ids is the first attempted pair in pairwise
        mode, or the representatives in MRCA mode.

        Internal-node indices become stale after topology changes or
        reordering. Retain the input topology alongside the table.
        Versioned tree-identity and Ma-unit metadata are retained in
        `table.attrs["toytree_timetree"]` for validation when applying ages.
        Plain CSV export does not preserve these attributes.

    Raises
    ------
    ToytreeError
        If required IDs, options, or overrides are invalid, or
        on_conflict="raise" detects conflicting adjacent ages. Transport
        exceptions propagate when on_error="raise".

    Examples
    --------
    >>> tree = toytree.tree("((human,chimp),gorilla);")
    >>> tree = tree.set_node_data(
    ...     "ncbi_id", {"human": 9606, "chimp": 9598, "gorilla": 9593})
    >>> ages = toytree.otol.get_timetree_node_ages(
    ...     tree, on_conflict="raise", on_error="raise")
    >>> ages[["age", "status", "age_set_method"]]

    Notes
    -----
    Apply a reviewed table with :func:`apply_timetree_node_ages`. It validates
    complete finite ages, parent-child chronology, and recorded tree identity
    before setting extant tips to zero and replacing branch lengths.
    A retrieved TimeTree estimate is not an independent calibration, and
    overlapping pairs or nodes may reuse the same published studies.
    """
    return _get_default_client().get_timetree_node_ages(
        tree=tree,
        endpoint=endpoint,
        data=data,
        max_pairs=max_pairs,
        age_source=age_source,
        on_conflict=on_conflict,
        impute_missing=impute_missing,
        on_error=on_error,
    )


if __name__ == "__main__":
    pass
