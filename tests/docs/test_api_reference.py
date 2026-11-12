"""Contracts for the static documentation build and its public API inventory."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

griffe = pytest.importorskip(
    "griffe", reason="API reference tests require the docs extra"
)
pytest.importorskip("mkdocstrings", reason="API reference tests require the docs extra")
pytest.importorskip("yaml", reason="API reference tests require the docs extra")

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "api_reference", ROOT / "docs/api_reference.py"
)
api = importlib.util.module_from_spec(spec)
spec.loader.exec_module(api)


@pytest.fixture(scope="module")
def inventory():
    """Use the real public registry without importing implementation modules."""
    sections = json.loads((ROOT / "docs/api_sections.json").read_text())["sections"]
    before = {name for name in sys.modules if name.startswith("toytree")}
    result = api.collect_api(ROOT, sections)
    assert {name for name in sys.modules if name.startswith("toytree")} == before
    return result


def record(inventory, name):
    """Resolve a public name or calling-form alias to its shared record."""
    canonical = inventory["aliases"].get(name, name)
    return next(obj for obj in inventory["objects"] if obj["name"] == canonical)


def test_every_supported_subpackage_is_selected(inventory):
    """New root-level subpackages must not silently vanish from the reference."""
    declared = api.literal_assignments(ROOT / "toytree/__init__.py")["_LAZY_SUBMODULES"]
    selected = {s["module"] for s in inventory["sections"]}
    assert set(declared.values()) <= selected


def test_public_exports_match_runtime_registries(inventory):
    """Check the independently loaded lightweight export declarations."""
    import toytree

    for module in (
        toytree.pcm,
        toytree.mod,
        toytree.annotate,
        toytree.io,
        toytree.data,
    ):
        expected = {module.__name__ + "." + name for name in module.__all__}
        actual = {
            name
            for name in inventory["exports"]
            if name.rsplit(".", 1)[0] == module.__name__
        }
        assert actual == expected


@pytest.mark.parametrize(
    "name",
    [
        "toytree.infer.infer_distance_tree",
        "toytree.infer.infer_likelihood_tree",
        "toytree.infer.bootstrap_distance_tree",
        "toytree.infer.bootstrap_likelihood_tree",
    ],
)
def test_high_level_inference_controls_are_documented(inventory, name):
    """The reference retains model estimation and bootstrap controls."""
    params = {p["name"] for p in record(inventory, name)["parameters"]}
    assert {"model", "rate_mixture", "fixed_parameters", "support_method"} <= params
    if ".infer_" in name:
        assert "json_file" in params


def test_tree_bindings_share_docs_but_have_bound_signatures(inventory):
    """Module functions and instance methods share docs without a spurious tree arg."""
    obj = record(inventory, "toytree.mod.root")
    assert record(inventory, "tree.root") is obj
    assert record(inventory, "tree.mod.root") is obj
    assert "root(tree:" in obj["signature"]
    assert all("root(*query:" in alias["signature"] for alias in obj["aliases"])
    assert record(inventory, "tree.copy")["name"] == "toytree.ToyTree.copy"
    assert record(inventory, "tree.pcm.pgls")["name"] == "toytree.pcm.pgls"
    assert record(inventory, "tree.annotate.set_axes_ticks_external")[
        "signature"
    ].startswith("tree.annotate.set_axes_ticks_external(axes:")
    assert "toytree.annotate.set_axes_ticks_external" not in inventory["exports"]


def test_no_private_or_experimental_public_paths(inventory):
    """Implementation locations must not become advertised public names."""
    for obj in inventory["objects"]:
        assert all(not part.startswith("_") for part in obj["name"].split("."))
        assert ".experimental." not in obj["target"]
        assert "alien_tree" not in obj["name"]
    assert len({o["target"] for o in inventory["objects"]}) == len(inventory["objects"])


def test_drawing_exports_exclude_external_types_and_renderers(inventory):
    """Drawing exports resolve statically without documenting Toyplot or internals."""
    names = {
        name for name in inventory["exports"] if name.startswith("toytree.drawing.")
    }
    assert names == {
        "toytree.drawing.draw_toytree",
        "toytree.drawing.ToyTreeMark",
        "toytree.drawing.TreeDomainMark",
    }


def test_agent_files_have_resolved_content_and_matching_metadata(inventory, tmp_path):
    """Agent output must contain documentation, not unresolved build directives."""
    for section in inventory["sections"]:
        if section["tutorial"]:
            (tmp_path / section["tutorial"]).write_text("# Example tutorial\n")
    api.write_reference(inventory, tmp_path, "https://example.org/toytree/")
    data = json.loads((tmp_path / "reference/api.json").read_text())
    assert data["source_commit"] == inventory["source_commit"]
    assert data["version"] == inventory["version"]
    text = (tmp_path / "reference/toytree-infer.txt").read_text()
    obj = record(inventory, "toytree.infer.infer_distance_tree")
    assert obj["signature"] in text
    assert obj["docstring"].splitlines()[0] in text
    assert "::: " not in text
    assert "toytree.infer.infer_distance_tree" in data["exports"]
    assert "/toytree/reference/toytree-infer.txt" in (tmp_path / "llms.txt").read_text()
    for obj in data["objects"]:
        assert obj["url"].endswith("#" + obj["name"])
        assert obj["markdown_url"].endswith(".txt")
    drawing = (tmp_path / "reference/drawing.md").read_text()
    plain_drawing = (tmp_path / "reference/drawing.txt").read_text()
    for name in [
        "tree.draw",
        "trees.draw",
        "toytree.core.TreeStyle",
        "toytree.layout.LinearLayout",
        "tree.annotate.add_tip_text",
        "toytree.drawing.ToyTreeMark",
    ]:
        obj = record(inventory, name)
        assert f".md#{obj['name']}" in drawing
        assert obj["url"] in plain_drawing
    assert "[Drawing](drawing.md)" in (tmp_path / "reference/index.md").read_text()
    assert "/reference/drawing.txt" in (tmp_path / "llms.txt").read_text()


def test_missing_tutorial_fails_before_build(inventory, tmp_path):
    """Catch broken curated links while generating, before publishing a site."""
    with pytest.raises(ValueError, match="Missing tutorial"):
        api.write_reference(inventory, tmp_path, "https://example.org/toytree/")


def test_cross_reference_inventory_uses_public_names(inventory, tmp_path):
    """External references resolve canonical and bound names to public anchors."""
    from mkdocstrings import Inventory

    obj = record(inventory, "toytree.mod.root")
    selected = {"version": inventory["version"], "objects": [obj]}
    page = tmp_path / "reference/toytree-mod/index.html"
    page.parent.mkdir(parents=True)
    page.write_text(f'<h2 id="{obj["name"]}">Root</h2>')
    (page.parent.parent / "toytree-mod.txt").write_text("# Root\nResolved docs.\n")
    api.finish_reference(selected, tmp_path)
    with (tmp_path / "objects.inv").open("rb") as stream:
        result = Inventory.parse_sphinx(stream)
    assert obj["name"] in result
    assert obj["target"] not in result
    assert result["tree.root"].uri == result[obj["name"]].uri
    assert result["tree.mod.root"].uri.endswith("#toytree.mod.root")

    page.write_text('<h2 id="wrong-anchor">Root</h2>')
    with pytest.raises(ValueError, match="Missing public HTML anchor"):
        api.finish_reference(selected, tmp_path)


def test_unmanaged_build_directory_is_not_removed(tmp_path, monkeypatch):
    """A coincidentally named directory must not be removed by the builder."""
    monkeypatch.setitem(sys.modules, "api_reference", api)
    spec = importlib.util.spec_from_file_location(
        "build_docs", ROOT / "docs/build_docs.py"
    )
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    stage = tmp_path / "build/api-reference"
    stage.mkdir(parents=True)
    sentinel = stage / "personal.txt"
    sentinel.write_text("keep")
    with pytest.raises(ValueError, match="unmanaged"):
        builder.prepare(tmp_path)
    assert sentinel.read_text() == "keep"
