# ruff: noqa: D103
"""Offline tests for the public OpenTree client and tree builders."""

from __future__ import annotations

import inspect
from pathlib import Path

import pandas as pd
import pytest

import toytree
from toytree.core import ToyTree
from toytree.otol.src import induced_tree, otol
from toytree.otol.src._transport import JSONServiceClient
from toytree.utils import ToytreeError


def _resolved(ids=(1, 2, 3, 4)) -> pd.DataFrame:
    names = {1: "Alpha one", 2: "Alpha two", 3: "Beta three", 4: "Beta four"}
    return pd.DataFrame(
        {
            "key": [f"k{i}" for i in ids],
            "query": [f"q{i}" for i in ids],
            "status": ["matched"] * len(ids),
            "matched_name": [names[i] for i in ids],
            "ott_id": pd.array(ids, dtype="Int64"),
            "ncbi_id": pd.array([100 + i for i in ids], dtype="Int64"),
        }
    )


def _lineages(ids=(1, 2, 3, 4)) -> list[dict]:
    genera = {1: (11, "Alpha"), 2: (11, "Alpha"), 3: (12, "Beta"), 4: (12, "Beta")}
    names = {1: "Alpha one", 2: "Alpha two", 3: "Beta three", 4: "Beta four"}
    rows = []
    for ott in ids:
        genus, genus_name = genera[ott]
        rows.append(
            {
                "ott_id": ott,
                "name": names[ott],
                "rank": "species",
                "lineage": [
                    {"ott_id": genus, "name": genus_name, "rank": "genus"},
                    {"ott_id": 40, "name": "Family Z", "rank": "family"},
                    {"ott_id": 99, "name": "Life", "rank": "no rank"},
                ],
            }
        )
    return rows


def test_query_normalization_and_raw_endpoint_payloads(monkeypatch):
    client = otol._OTOLClient(cache=False)
    calls = []

    def request(endpoint, payload, **kwargs):
        calls.append((endpoint, payload, kwargs))
        if endpoint == "tnrs/match_names":
            return {
                "results": [
                    {"name": name, "matches": [{"taxon": {"ott_id": idx + 1}}]}
                    for idx, name in enumerate(payload["names"])
                ]
            }
        if endpoint == "tree_of_life/node_info":
            return {"results": [{"node_id": i} for i in payload["node_ids"]]}
        if endpoint == "tree_of_life/mrca":
            return {"mrca": {"node_id": "ott99"}}
        if endpoint == "taxonomy/taxon_info":
            return {"ott_id": payload["ott_id"]}
        if endpoint == "taxonomy/about":
            return {"name": "ott"}
        if endpoint in {"tree_of_life/subtree", "tree_of_life/induced_subtree"}:
            return {"newick": "(ott1,ott2);", "broken": {}}
        raise AssertionError(endpoint)

    monkeypatch.setattr(client, "_request_json", request)
    assert client._query_to_node_ids([1, "ott2", "Alpha one"]) == [
        "ott1",
        "ott2",
        "ott1",
    ]
    assert len(client.fetch_json_node_info([1, 2])) == 2
    assert client.fetch_json_mrca([1, 2])["mrca"]["node_id"] == "ott99"
    assert client.fetch_json_taxon_info([1, 2]) == [{"ott_id": 1}, {"ott_id": 2}]
    assert client.fetch_json_taxonomy_about()["name"] == "ott"
    assert "newick" in client.fetch_json_subtree(1)
    assert "newick" in client.fetch_json_induced_subtree([1, 2])
    assert any(kwargs.get("use_cache") for _, _, kwargs in calls)


def test_query_rejects_empty_unmatched_and_ambiguous(monkeypatch):
    client = otol._OTOLClient(cache=False)
    with pytest.raises(ToytreeError, match="empty"):
        client._query_to_node_ids([""])
    monkeypatch.setattr(
        client,
        "fetch_json_match_names",
        lambda names: [{"name": names[0], "matches": []}],
    )
    with pytest.raises(ToytreeError, match="unmatched"):
        client._query_to_node_ids(["unknown"])
    monkeypatch.setattr(
        client,
        "fetch_json_match_names",
        lambda names: [{"name": names[0], "matches": [{}, {}]}],
    )
    with pytest.raises(ToytreeError, match="ambiguous"):
        client._query_to_node_ids(["ambiguous"])


def test_resolve_names_preserves_order_keys_and_ids(monkeypatch):
    client = otol._OTOLClient(cache=False)
    payload = {
        "results": [
            {
                "id": "Alpha one",
                "matches": [
                    {
                        "is_synonym": False,
                        "taxon": {
                            "ott_id": 1,
                            "name": "Alpha one",
                            "unique_name": "Alpha one",
                            "rank": "species",
                            "tax_sources": ["ncbi:101"],
                        },
                    }
                ],
            },
            {"id": "Missing", "matches": []},
        ]
    }
    monkeypatch.setattr(
        client, "fetch_json_match_names", lambda *args, **kwargs: payload["results"]
    )
    table = client.resolve_taxonomic_names(
        {"a": "Alpha one", "b": "Missing"},
        on_unresolved="ignore",
    )
    assert table["key"].tolist() == ["a", "b"]
    assert table["status"].tolist() == ["matched", "unmatched"]
    assert table.loc[0, "ott_id"] == 1
    assert table.loc[0, "ncbi_id"] == 101


def test_resolved_table_validation_does_not_mutate_input():
    client = otol._OTOLClient(cache=False)
    frame = _resolved().drop(columns="ncbi_id")
    before = frame.copy(deep=True)
    checked = client._validate_resolved_taxa_table(frame)
    pd.testing.assert_frame_equal(frame, before)
    assert "ncbi_id" in checked
    bad = frame.copy()
    bad.loc[0, "status"] = "unmatched"
    with pytest.raises(ToytreeError, match="unresolved"):
        client._validate_resolved_taxa_table(bad)


def test_taxonomy_builder_uses_identity_trie_and_metadata(monkeypatch):
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: _lineages()
    )
    tree = client.fetch_tree_from_taxonomy(_resolved())
    assert isinstance(tree, ToyTree)
    assert set(tree.get_tip_labels()) == {
        "Alpha_one_ott1",
        "Alpha_two_ott2",
        "Beta_three_ott3",
        "Beta_four_ott4",
    }
    alpha = tree.get_mrca_node("Alpha_one_ott1", "Alpha_two_ott2")
    beta = tree.get_mrca_node("Beta_three_ott3", "Beta_four_ott4")
    assert alpha.name == "Alpha_ott11"
    assert beta.name == "Beta_ott12"
    assert alpha.ott_id == 11
    assert alpha.taxonomic_rank == "genus"
    assert tree.treenode.name == "Life_ott99"
    assert all(node.dist == 1 for node in tree if not node.is_root())


def test_taxonomy_builder_forces_queried_ancestor_to_tip(monkeypatch):
    records = _lineages((1, 2))
    records.insert(
        0,
        {
            "ott_id": 11,
            "name": "Alpha",
            "rank": "genus",
            "lineage": [
                {"ott_id": 40, "name": "Family Z", "rank": "family"},
                {"ott_id": 99, "name": "Life", "rank": "no rank"},
            ],
        },
    )
    resolved = pd.concat(
        [
            pd.DataFrame(
                {
                    "query": ["Alpha"],
                    "status": ["matched"],
                    "matched_name": ["Alpha"],
                    "ott_id": pd.array([11], dtype="Int64"),
                    "ncbi_id": pd.array([111], dtype="Int64"),
                }
            ),
            _resolved((1, 2)),
        ],
        ignore_index=True,
    )
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: records
    )
    forced = client.fetch_tree_from_taxonomy(resolved, force_as_tips=True)
    natural = client.fetch_tree_from_taxonomy(resolved, force_as_tips=False)
    assert "Alpha_ott11" in forced.get_tip_labels()
    assert "Alpha_ott11" not in natural.get_tip_labels()
    assert natural.get_nodes("Alpha_ott11")[0].is_leaf() is False


def test_taxonomy_builder_rejects_duplicate_ids_and_labels(monkeypatch):
    client = otol._OTOLClient(cache=False)
    duplicate = pd.concat([_resolved((1, 2)), _resolved((1,))], ignore_index=True)
    with pytest.raises(ToytreeError, match="duplicate ott_id"):
        client.fetch_tree_from_taxonomy(duplicate)
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: _lineages((1, 2))
    )
    with pytest.raises(ToytreeError, match="duplicate labels"):
        client.fetch_tree_from_taxonomy(_resolved((1, 2)), label_template="same")


def test_synthesis_builder_unconstrained_and_broken(monkeypatch):
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": (
                "(Alpha_one_ott1,(Alpha_two_ott2,Beta_three_ott3)" "mrcaott2ott3)root;"
            ),
            "broken": {"ott4": "mrcaott2ott3"},
        },
    )
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: _lineages()
    )
    tree = client.fetch_tree_from_synthesis(
        _resolved(),
        constrain_by_taxonomy=False,
    )
    assert isinstance(tree, ToyTree)
    assert set(tree.get_tip_labels()) == {
        "Alpha_one_ott1",
        "Alpha_two_ott2",
        "Beta_three_ott3",
        "Beta_four_ott4",
    }
    node = tree.get_mrca_node("Alpha_two_ott2", "Beta_three_ott3", "Beta_four_ott4")
    assert set(node.get_leaf_names()) == {
        "Alpha_two_ott2",
        "Beta_three_ott3",
        "Beta_four_ott4",
    }


def test_synthesis_builder_can_lock_taxonomy_clades(monkeypatch):
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": (
                "((Alpha_one_ott1,Beta_three_ott3)," "(Alpha_two_ott2,Beta_four_ott4));"
            ),
            "broken": {},
        },
    )
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: _lineages()
    )
    tree = client.fetch_tree_from_synthesis(_resolved(), constrain_by_taxonomy=True)
    alpha = tree.get_mrca_node("Alpha_one_ott1", "Alpha_two_ott2")
    assert set(alpha.get_leaf_names()) == {"Alpha_one_ott1", "Alpha_two_ott2"}


@pytest.mark.parametrize(
    "label_template", ["{matched_name}_ott{ott_id}", "{matched_name}", "{key}"]
)
def test_synthesis_refines_taxonomy_polytomy_by_ott_identity(
    monkeypatch, label_template
):
    """Synthesis resolves a named taxonomy polytomy under any output labels."""
    client = otol._OTOLClient(cache=False)
    records = _lineages()
    # Three ingroup species share a taxonomy parent; species 4 is outside it.
    for record in records:
        record["lineage"] = record["lineage"][1:]
        if record["ott_id"] != 4:
            record["lineage"].insert(
                0, {"ott_id": 11, "name": "Ingroup", "rank": "family"}
            )
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: records
    )
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": (
                "(((Species_one_ott1,Species_two_ott2),"
                "Species_three_ott3),Species_four_ott4);"
            ),
            "broken": {},
        },
    )
    resolved = _resolved()
    before = resolved.copy(deep=True)
    tree = client.fetch_tree_from_synthesis(resolved, label_template=label_template)
    tips = {int(tip.ott_id): tip for tip in tree[: tree.ntips]}
    assert set(tips) == {1, 2, 3, 4}
    assert {
        int(t.ott_id) for t in tree.get_mrca_node(tips[1], tips[2]).iter_leaves()
    } == {1, 2}
    ingroup = tree.get_mrca_node(tips[1], tips[2], tips[3])
    assert {int(t.ott_id) for t in ingroup.iter_leaves()} == {1, 2, 3}
    assert ingroup.ott_id == 11
    assert ingroup.taxonomic_rank == "family"
    assert all(tip.ncbi_id == 100 + ott for ott, tip in tips.items())
    expected = client._coerce_resolved_taxa(resolved, label_template)
    assert {ott: tip.name for ott, tip in tips.items()} == expected
    assert tree.treenode.is_root()
    assert all(child.up is node for node in tree for child in node.children)
    pd.testing.assert_frame_equal(resolved, before)


@pytest.mark.parametrize("compatible", [True, False])
def test_synthesis_refinement_preserves_multitip_taxonomy_children(
    monkeypatch, compatible
):
    """Refinement groups whole taxonomy children, never splits a locked clade."""
    client = otol._OTOLClient(cache=False)
    records = _lineages()
    for record in records[2:]:
        record["lineage"] = record["lineage"][1:]
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: records
    )
    newick = (
        "(((ott1,ott2),ott3),ott4);" if compatible else "(((ott1,ott3),ott2),ott4);"
    )
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": newick,
            "broken": {},
        },
    )
    tree = client.fetch_tree_from_synthesis(_resolved())
    tips = {int(tip.ott_id): tip for tip in tree[: tree.ntips]}
    alpha = tree.get_mrca_node(tips[1], tips[2])
    assert {int(t.ott_id) for t in alpha.iter_leaves()} == {1, 2}
    assert alpha.ott_id == 11
    combined = tree.get_mrca_node(tips[1], tips[2], tips[3])
    expected = {1, 2, 3} if compatible else {1, 2, 3, 4}
    assert {int(t.ott_id) for t in combined.iter_leaves()} == expected


def test_synthesis_refinement_retains_taxa_missing_from_synthesis(monkeypatch):
    """Incomplete synthesis must not delete taxonomy children to gain resolution."""
    client = otol._OTOLClient(cache=False)
    records = _lineages()
    for record in records:
        record["lineage"] = record["lineage"][1:]
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: records
    )
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": "((ott1,ott2),ott3);",
            "broken": {"ott4": "ott40"},
        },
    )
    tree = client.fetch_tree_from_synthesis(_resolved())
    assert {int(tip.ott_id) for tip in tree[: tree.ntips]} == {1, 2, 3, 4}
    family = next(n for n in tree if n.ott_id == 40)
    assert len(family.children) == 4


def test_deprecated_newick_wrappers_return_roundtrippable_strings(monkeypatch):
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(
        client, "fetch_json_taxon_info", lambda *args, **kwargs: _lineages()
    )
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *args, **kwargs: {
            "newick": (
                "((Alpha_one_ott1,Alpha_two_ott2)," "(Beta_three_ott3,Beta_four_ott4));"
            ),
            "broken": {},
        },
    )
    with pytest.warns(DeprecationWarning):
        taxonomy_newick = client.fetch_newick_subtree_from_taxonomy(_resolved())
    with pytest.warns(DeprecationWarning):
        synthesis_newick = client.fetch_newick_induced_tree_otol(_resolved())
    assert type(taxonomy_newick) is str
    assert type(synthesis_newick) is str
    assert toytree.tree(taxonomy_newick).ntips == 4
    assert toytree.tree(synthesis_newick).ntips == 4


@pytest.mark.parametrize(
    "label, expected",
    [
        ("ott312031", 312031),
        ("Homininae_ott312031", 312031),
        ("'Homininae ott312031'", 312031),
        ("OTT312031", 312031),
        ("mrcaott83926ott84217", None),
        ("mrcaott83926ott770295", None),
        ("some_ott12_extra", None),
        ("root", None),
        ("", None),
    ],
)
def test_taxonomic_label_parser_excludes_synthetic_node_ids(label, expected):
    assert induced_tree._parse_ott_id_from_label(label) == expected


@pytest.mark.parametrize("builder", ["taxonomy", "synthesis"])
def test_tree_builders_reuse_lineage_ncbi_mappings(monkeypatch, builder):
    client = otol._OTOLClient(cache=False)
    records = _lineages()
    for record in records:
        record["tax_sources"] = ["ncbi:{}".format(200 + record["ott_id"])]
        for taxon in record["lineage"]:
            taxon["tax_sources"] = ["ncbi:5011"] if taxon["ott_id"] == 11 else []
    calls = []

    def taxon_info(query, **kwargs):
        calls.append((query, kwargs))
        assert query == [1, 2, 3, 4]
        return records

    monkeypatch.setattr(client, "fetch_json_taxon_info", taxon_info)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *a, **k: {
            "newick": "((ott1,ott2)Alpha_ott11,(ott3,ott4)Beta_ott12)Family_ott40;",
        },
    )
    resolved = _resolved()
    resolved.loc[1, "ncbi_id"] = pd.NA
    before = resolved.copy(deep=True)
    if builder == "taxonomy":
        tree = client.fetch_tree_from_taxonomy(resolved)
    else:
        tree = client.fetch_tree_from_synthesis(resolved, constrain_by_taxonomy=False)
    by_ott = {n.ott_id: n for n in tree}
    assert by_ott[11].ncbi_id == 5011
    assert pd.isna(by_ott[12].ncbi_id)
    assert by_ott[1].ncbi_id == 101  # explicit resolution-table value wins
    assert by_ott[2].ncbi_id == 202  # missing entry filled from taxonomy
    assert len(calls) == 1
    pd.testing.assert_frame_equal(resolved, before)


def test_synthesis_fetches_unseen_taxa_once_and_leaves_mrca_unmapped(monkeypatch):
    client = otol._OTOLClient(cache=False)
    calls = []

    def taxon_info(query, **kwargs):
        calls.append(query)
        if kwargs.get("include_lineage"):
            return _lineages()
        assert query == [55, 77]
        return [
            {"ott_id": 55, "tax_sources": ["ncbi:555"]},
            {"ott_id": 77, "tax_sources": ["gbif:777"]},
        ]

    monkeypatch.setattr(client, "fetch_json_taxon_info", taxon_info)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *a, **k: {
            "newick": (
                "((((ott1,ott2)Novel_ott55)Novel_ott55,ott3)"
                "Other_ott77,ott4)mrcaott1ott4;"
            ),
        },
    )
    tree = client.fetch_tree_from_synthesis(_resolved(), constrain_by_taxonomy=False)
    novel = [n for n in tree if n.name == "Novel_ott55"]
    assert len(novel) == 2
    assert all(n.ott_id == 55 and n.ncbi_id == 555 for n in novel)
    other = tree.get_nodes("Other_ott77")[0]
    assert other.ott_id == 77 and pd.isna(other.ncbi_id)
    assert pd.isna(tree.treenode.ott_id)
    assert pd.isna(tree.treenode.ncbi_id)
    assert tree.treenode.name == "mrcaott1ott4"
    assert calls == [[1, 2, 3, 4], [55, 77]]


def test_synthetic_mrca_does_not_create_a_false_queried_ancestor_tip(monkeypatch):
    client = otol._OTOLClient(cache=False)
    monkeypatch.setattr(client, "fetch_json_taxon_info", lambda *a, **k: _lineages())
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *a, **k: {
            "newick": "(ott1,ott2)mrcaott3ott4;",
        },
    )
    tree = client.fetch_tree_from_synthesis(_resolved(), constrain_by_taxonomy=False)
    assert {n.ott_id for n in tree[: tree.ntips]} == {1, 2}
    assert tree.treenode.name == "mrcaott3ott4"
    assert pd.isna(tree.treenode.ott_id)
    assert pd.isna(tree.treenode.ncbi_id)


@pytest.mark.parametrize("force_as_tips", [True, False])
def test_queried_synthesis_ancestor_retains_identity(monkeypatch, force_as_tips):
    client = otol._OTOLClient(cache=False)
    resolved = _resolved((1, 2))
    resolved.loc[len(resolved)] = ["ancestor", "Alpha", "matched", "Alpha", 11, 511]
    records = _lineages((1, 2))
    records.append(
        {"ott_id": 11, "name": "Alpha", "lineage": [], "tax_sources": ["ncbi:5011"]}
    )
    monkeypatch.setattr(client, "fetch_json_taxon_info", lambda *a, **k: records)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *a, **k: {
            "newick": "(ott1,ott2)Alpha_ott11;",
        },
    )
    tree = client.fetch_tree_from_synthesis(
        resolved,
        constrain_by_taxonomy=False,
        force_as_tips=force_as_tips,
    )
    assert tree.treenode.ott_id == 11
    assert tree.treenode.ncbi_id == 511
    assert tree.ntips == 2 + force_as_tips


def test_synthesis_extra_metadata_lookup_failure_is_not_silenced(monkeypatch):
    client = otol._OTOLClient(cache=False)

    def taxon_info(query, **kwargs):
        if kwargs.get("include_lineage"):
            return _lineages()
        raise ToytreeError("taxonomy lookup failed")

    monkeypatch.setattr(client, "fetch_json_taxon_info", taxon_info)
    monkeypatch.setattr(
        client,
        "fetch_json_induced_subtree",
        lambda *a, **k: {
            "newick": "(ott1,ott2,ott3,ott4)Novel_ott55;",
        },
    )
    with pytest.raises(ToytreeError, match="taxonomy lookup failed"):
        client.fetch_tree_from_synthesis(_resolved(), constrain_by_taxonomy=False)


class _Response:
    status_code = 200
    text = "ok"

    def __init__(self, data):
        self.data = data

    def raise_for_status(self):
        return None

    def json(self):
        return self.data


class _Session:
    def __init__(self):
        self.calls = []
        self.closed = False

    def post(self, url, json, timeout):
        self.calls.append(("POST", url, json, timeout))
        return _Response({"value": json["value"]})

    def get(self, url, params, timeout):
        self.calls.append(("GET", url, params, timeout))
        return _Response({"value": params["value"]})

    def close(self):
        self.closed = True


def test_shared_transport_json_cache_and_external_session_lifecycle(tmp_path: Path):
    session = _Session()
    client = JSONServiceClient(
        "https://example.test/api",
        session=session,
        cache_dir=tmp_path,
        cache_ttl=None,
    )
    assert client._request_json("x", {"value": 1}, use_cache=True) == {"value": 1}
    assert client._request_json("x", {"value": 1}, use_cache=True) == {"value": 1}
    assert len(session.calls) == 1
    cache_files = list(tmp_path.rglob("*.json"))
    assert len(cache_files) == 1
    assert not list(tmp_path.rglob("*.pkl"))
    cache_files[0].write_text("truncated", encoding="utf-8")
    assert client._request_json("x", {"value": 1}, use_cache=True) == {"value": 1}
    assert len(session.calls) == 2
    client.close()
    assert session.closed is False


def test_client_configuration_validation_and_owned_session_close(monkeypatch):
    with pytest.raises(ValueError, match="base_url"):
        JSONServiceClient("not-a-url")
    with pytest.raises(ValueError, match="timeout"):
        JSONServiceClient("https://example.test", timeout=0)
    with pytest.raises(ValueError, match="max_retries"):
        JSONServiceClient("https://example.test", max_retries=-1)
    session = _Session()
    monkeypatch.setattr(JSONServiceClient, "_build_session", lambda *args: session)
    client = JSONServiceClient("https://example.test", cache=False)
    assert client.session is session
    client.close()
    assert session.closed is True


def test_public_api_signatures_and_exports():
    expected = {
        "configure_client": [
            "base_url",
            "timeout",
            "max_retries",
            "backoff_factor",
            "cache",
            "cache_dir",
            "cache_ttl",
            "session",
        ],
        "fetch_tree_from_taxonomy": ["resolved", "label_template", "force_as_tips"],
        "fetch_tree_from_synthesis": [
            "resolved",
            "label_template",
            "constrain_by_taxonomy",
            "force_as_tips",
        ],
        "fetch_newick_subtree_from_taxonomy": ["resolved", "label_template"],
        "fetch_newick_induced_tree_otol": [
            "resolved",
            "label_template",
            "constrain_by_taxonomy",
            "force_as_tips",
        ],
    }
    for name, params in expected.items():
        assert name in otol.__all__
        assert list(inspect.signature(getattr(otol, name)).parameters) == params
