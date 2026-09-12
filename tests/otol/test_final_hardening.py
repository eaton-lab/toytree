"""Regression tests for numeric validation, provenance, and optional caching."""

import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.otol.src import otol, timetree
from toytree.otol.src._transport import JSONServiceClient
from toytree.utils import ToytreeError


@pytest.mark.parametrize("value", [True, np.bool_(False), 1.5, np.inf, np.nan, -1, 0])
def test_ncbi_ids_do_not_truncate_invalid_numbers(value):
    """Taxonomy IDs cannot silently become a different valid integer."""
    with pytest.raises(ToytreeError):
        timetree._TimeTreeClient._coerce_ncbi_id(value, "test")


@pytest.mark.parametrize("value", [11, np.int64(11), 11.0, "11"])
def test_ncbi_ids_accept_lossless_integer_representations(value):
    """Pandas integer-valued floats and CSV digit strings remain supported."""
    assert timetree._TimeTreeClient._coerce_ncbi_id(value, "test") == 11


@pytest.mark.parametrize("value", [True, 0, -1, 1.5, np.nan, "2"])
def test_max_pairs_requires_positive_integer(value):
    """Invalid query budgets fail before feature lookup or HTTP requests."""
    client = timetree._TimeTreeClient(cache=False)
    with pytest.raises(ToytreeError, match="max_pairs"):
        client.get_timetree_node_ages(toytree.tree("(A,B);"), max_pairs=value)


@pytest.mark.parametrize("index", [True, 0.5, "0", 0.0])
def test_override_indices_are_not_coerced(index):
    """Overrides must identify an exact integer node index."""
    client = timetree._TimeTreeClient(cache=False)
    with pytest.raises(ToytreeError, match="integer node idx"):
        client._coerce_override_series(
            toytree.tree("(A,B);"), pd.Series([11], index=[index])
        )


def test_pairwise_provenance_records_actual_fallback_sources(monkeypatch):
    """Successful ages and their actual sources remain parallel and auditable."""
    client = timetree._TimeTreeClient(cache=False)
    responses = iter(
        [
            {"adjusted_age": 5, "precomputed_age": 4},
            {"adjusted_age": float("inf"), "precomputed_age": 7},
        ]
    )
    monkeypatch.setattr(
        client, "fetch_json_timetree_pairwise", lambda *a, **k: next(responses)
    )
    row = client._query_pairwise_node(3, [[11], [22, 33]], 2, "adjusted", "raise")
    assert row["age"] == 6
    assert row["age_source"] == "mixed"
    assert row["pairwise_ages"] == (5.0, 7.0)
    assert row["pairwise_age_sources"] == ("adjusted", "precomputed")
    assert row["n_pairs_success"] == 2


def test_pairwise_errors_keep_the_transport_reason(monkeypatch):
    """An HTTP failure is not relabeled as a successful response missing age."""
    client = timetree._TimeTreeClient(cache=False)

    def fail(*args, **kwargs):
        raise ToytreeError("service unavailable")

    monkeypatch.setattr(client, "fetch_json_timetree_pairwise", fail)
    row = client._query_pairwise_node(2, [[11], [22]], 1, "adjusted", "ignore")
    assert row["status"] == "error"
    assert row["reason"] == "service unavailable"


@pytest.mark.parametrize("name", ["timeout", "backoff_factor", "cache_ttl"])
@pytest.mark.parametrize("value", [True, float("nan"), float("inf"), -1])
def test_transport_rejects_nonfinite_settings(name, value):
    """Invalid transport settings fail at construction, not during a request."""
    with pytest.raises(ValueError):
        JSONServiceClient("https://example.org/", **{name: value})


def test_cache_nonfinite_timestamp_is_a_miss(tmp_path):
    """A malformed timestamp cannot turn a corrupt entry into a permanent hit."""
    path = tmp_path / "cache.json"
    path.write_text(json.dumps({"created_at": float("nan"), "data": {"old": 1}}))
    client = JSONServiceClient("https://example.org/", cache_dir=tmp_path)
    assert client._cache_read(path) is None


def test_optional_cache_failure_preserves_successful_response(monkeypatch, tmp_path):
    """A read-only cache does not discard a valid remote response."""
    response = SimpleNamespace(
        raise_for_status=lambda: None,
        json=lambda: {"ok": True},
        status_code=200,
        text="",
    )
    session = SimpleNamespace(post=lambda *a, **k: response)
    client = JSONServiceClient(
        "https://example.org/", session=session, cache_dir=tmp_path
    )

    def fail(*args):
        raise PermissionError("read-only cache")

    monkeypatch.setattr(client, "_cache_write", fail)
    with pytest.warns(RuntimeWarning, match="cache write failed"):
        assert client._request_json("test", use_cache=True) == {"ok": True}


@pytest.mark.parametrize("query", [[], True, 0, -1])
def test_invalid_raw_otol_queries_fail_locally(query):
    """Empty queries and invalid numeric OTT IDs are rejected locally."""
    with pytest.raises(ToytreeError):
        otol._OTOLClient(cache=False)._query_to_node_ids(query)


def test_incomplete_name_response_cannot_produce_empty_node_ids(monkeypatch):
    """A malformed TNRS response must not silently truncate the query."""
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(client, "fetch_json_match_names", lambda names: [])
    with pytest.raises(ToytreeError, match="response count"):
        client._query_to_node_ids(["Homo sapiens"])


def test_synthetic_mrca_without_taxon_has_actionable_error(monkeypatch):
    """A synthetic-only MRCA is not an OTT taxonomy node."""
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client, "fetch_json_node_info", lambda *a, **k: [{"taxon": None}]
    )
    with pytest.raises(ToytreeError, match="could not resolve taxon"):
        client._taxon_payload_from_query("mrcaott1ott2")


@pytest.mark.parametrize("policy", ["raise", "warn"])
def test_imputation_conflicts_follow_requested_policy(monkeypatch, capsys, policy):
    """New conflicts after filling a missing age cannot bypass validation."""
    tree = toytree.tree("((A,B),C);").set_node_data("ncbi_id", {0: 11, 1: 22, 2: 33})
    client = timetree._TimeTreeClient(cache=False)
    monkeypatch.setattr(
        client, "fetch_json_timetree_pairwise", lambda *a, **k: {"adjusted_age": 5}
    )

    def impute(tree, table):
        table.loc[tree.ntips, "age"] = 10
        return table

    monkeypatch.setattr(client, "_impute_missing_internal_ages", impute)
    if policy == "raise":
        with pytest.raises(ToytreeError, match="after imputation"):
            client.get_timetree_node_ages(tree, impute_missing=True, on_conflict=policy)
    else:
        client.get_timetree_node_ages(tree, impute_missing=True, on_conflict=policy)
        assert "after imputation" in capsys.readouterr().err
