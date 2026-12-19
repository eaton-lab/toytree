"""Workflow guide examples, downloadable inputs, and publication contracts."""

import csv
import json
import re
import xml.etree.ElementTree as ET
from decimal import Decimal, InvalidOperation
from pathlib import Path

import numpy as np
import pytest

import toytree
from docs.cli_docs import DOCS, PAGES, blocks, help_links, normalize_svg, publish
from toytree.cli.cli_figure import execute_spec
from toytree.cli.main import _get_subcommand_names, setup_parsers


def _canonical_preview_svg(source):
    """Compare saved pies without distinguishing equivalent SVG encodings.

    Library versions can put a half-circle infinitesimally above or below
    pi before coordinates are serialized. At exactly antipodal endpoints,
    the large-arc flag no longer changes a circular arc. Preserve all other
    geometry, the sweep direction, and every non-path attribute verbatim.
    """
    root = ET.fromstring(source)
    for element in root.iter():
        if element.tag.rsplit("}", 1)[-1] != "path":
            continue
        tokens = element.get("d", "").split()
        if len(tokens) != 17 or [tokens[i] for i in (0, 3, 6, 14)] != [
            "M",
            "L",
            "A",
            "L",
        ]:
            continue
        indices = (1, 2, 4, 5, 7, 8, 9, 12, 13, 15, 16)
        try:
            values = {i: Decimal(tokens[i]) for i in indices}
        except InvalidOperation:
            continue
        if not all(value.is_finite() for value in values.values()):
            continue
        if any(values[i] != 0 for i in (1, 2, 15, 16)):
            continue
        # No tolerance: only identically zero coordinates are normalized.
        for i, value in values.items():
            if value == 0:
                tokens[i] = "0"
        x1, y1, x2, y2 = (values[i] for i in (4, 5, 12, 13))
        radius = values[7]
        if (
            radius > 0
            and values[8] == radius
            and values[9] == 0
            and x1 == -x2
            and y1 == -y2
            and x1 * x1 + y1 * y1 == radius * radius
            and tokens[10] in ("0", "1")
        ):
            tokens[10] = "0"
        element.set("d", " ".join(tokens))
    return ET.tostring(root)


def test_preview_comparison_accepts_equivalent_semicircle_encodings():
    first = '<svg><path d="M 0 0 L -9.0 0.0 A 9 9 0 1 1 9.0 0.0 L 0 0"/></svg>'
    second = first.replace("0.0", "-0.0").replace("0 1 1", "0 0 1")
    assert _canonical_preview_svg(first) == _canonical_preview_svg(second)


@pytest.mark.parametrize(
    "change",
    [
        ("9.0 0.0 L", "8.0 0.0 L"),  # Endpoint.
        ("9 9 0", "10 10 0"),  # Radius.
        ("0 1 1", "0 1 0"),  # Sweep direction.
        ("<path ", '<path fill="red" '),  # Style.
    ],
)
def test_preview_comparison_retains_real_geometry_and_style_changes(change):
    source = '<svg><path d="M 0 0 L -9.0 0.0 A 9 9 0 1 1 9.0 0.0 L 0 0"/></svg>'
    assert _canonical_preview_svg(source) != _canonical_preview_svg(
        source.replace(*change)
    )


def test_preview_comparison_retains_large_arc_flag_for_nonsemicircle():
    source = '<svg><path d="M 0 0 L -9 0 A 9 9 0 1 1 0 9 L 0 0"/></svg>'
    assert _canonical_preview_svg(source) != _canonical_preview_svg(
        source.replace("0 1 1", "0 0 1")
    )


def test_published_cli_sources_are_synchronized():
    """Canonical sources and published pages/downloads must not drift."""
    assert not publish(check=True)


def test_command_index_covers_registered_interface():
    """New commands must receive a discoverable workflow or explicit entrypoint note."""
    text = (DOCS / "command-line.md").read_text()
    for name in _get_subcommand_names(setup_parsers()):
        assert f"`{name}`" in text
    for row in text.split("## Command index", 1)[1].splitlines():
        if row.startswith("| ") and "`" in row:
            assert ".md" in row and row.count("](") == 2


def test_guide_sources_retain_legacy_anchors():
    """Previously published section bookmarks still have destinations."""
    from bs4 import BeautifulSoup
    from markdown import markdown

    path = Path(__file__).parent / "fixtures" / "cli-doc-anchors.json"
    for page, anchors in json.loads(path.read_text()).items():
        html = markdown((DOCS / f"{page}.md").read_text(), extensions=["toc", "tables"])
        soup = BeautifulSoup(html, "html.parser")
        for anchor in anchors:
            assert soup.find(id=anchor) is not None, (page, anchor)


def test_cli_help_links_resolve_to_canonical_workflow_sections():
    """Catch stale CLI footer URLs before publication, without needing a site build."""
    from urllib.parse import urlsplit

    from bs4 import BeautifulSoup
    from markdown import markdown

    pages = {
        page: BeautifulSoup(
            markdown((DOCS / f"{page}.md").read_text(), extensions=["toc", "tables"]),
            "html.parser",
        )
        for page in PAGES
    }
    links = help_links()
    assert ("toytree", "https://eaton-lab.org/toytree/command-line/") in links
    assert ("toytree", "https://eaton-lab.org/toytree/cli-for-agents/") in links
    for command, href in links:
        url = urlsplit(href)
        page = url.path.strip("/").split("/")[-1]
        assert page in pages, (command, href)
        if url.fragment:
            assert pages[page].find(id=url.fragment) is not None, (command, href)


def test_shared_inputs_and_typed_data(cli_doc_workflows):
    """Typed values, metadata, and sparse rows survive loading."""
    workdir, outputs = cli_doc_workflows
    tree = toytree.tree(workdir / "cli-data" / "annotated.nwk")
    restored = toytree.tree(workdir / "cli-data" / "restored.nwk")
    assert tree.feature_metadata == restored.feature_metadata
    for feature, kind in (
        ("habitat", "categorical"),
        ("habitat_probs", "probabilities"),
    ):
        metadata = tree.feature_metadata[feature]
        assert metadata["type"] == kind
        assert tuple(metadata["state_labels"]) == ("forest", "grassland")
    with (DOCS / "cli-assets" / "traits.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    for idx, row in enumerate(rows):
        node = tree[idx]
        assert node.name == row["name"]
        assert node.sample_id == row["sample_id"]
        assert type(node.sample_id) is str
        assert node.mass == float(row["mass"])
        assert type(node.mass) is float
        assert node.habitat_probs == json.loads(row["habitat_probs"])
        assert type(node.habitat_probs) is list
    for feature in ("mass", "sample_id", "habitat", "habitat_probs"):
        for original, recovered in zip(tree, restored):
            assert hasattr(original, feature) == hasattr(recovered, feature)
            if hasattr(original, feature):
                assert getattr(original, feature) == getattr(recovered, feature)
        assert not hasattr(tree[-1], feature)
    noted = toytree.tree(workdir / "cli-data" / "noted.nwk")
    assert noted.feature_metadata["habitat"]["notes"]["source"] == "field-survey"
    excerpt = next(
        result.stdout
        for script, result in zip(blocks("cli-data"), outputs["cli-data"])
        if "--long" in script
    )
    text = (DOCS / "cli-data.md").read_text()
    assert f"```output\n{excerpt.rstrip()}\n```" in text
    assert excerpt.index("forest") < excerpt.index("grassland")
    # Downloads are generated from this workflow, not hand-authored substitutes.
    assert (DOCS / "cli-assets" / "annotated.nwk").read_bytes() == (
        workdir / "cli-data" / "annotated.nwk"
    ).read_bytes()


def test_analysis_bundles_and_hyphy_export(cli_doc_workflows):
    """Examples produce posteriors, uncertainty, and untagged mixed ancestors."""
    workdir, _ = cli_doc_workflows
    directory = workdir / "cli-analysis"
    tree = toytree.tree(directory / "ancestral.nwk")
    meta = tree.feature_metadata["habitat_anc_posterior"]
    assert tuple(meta["state_labels"]) == ("forest", "grassland")
    for node in tree:
        assert len(node.habitat_anc_posterior) == 2
        assert np.isclose(sum(node.habitat_anc_posterior), 1)
    mass = toytree.tree(directory / "mass-anc.nwk")
    assert all(np.isfinite(n.mass_anc) and n.mass_anc_var >= 0 for n in mass)
    for method in ("ctmc", "bm"):
        bundle = directory / "results" / method
        assert (bundle / "tree.nwk").is_file()
        assert (bundle / "nodes.tsv").stat().st_size > 0
        record = json.loads((bundle / "results.json").read_text())
        assert record["schema_version"] == 1
        assert record["method"] == ("ctmc" if method == "ctmc" else "continuous")
    tagged = (directory / "hyphy.nwk").read_text()
    assert "a{forest}" in tagged and "d{grassland}" in tagged
    assert "{None}" not in tagged and "{Unassigned}" not in tagged
    assert tagged.count("{") == 10  # Eight tips and two unanimous sister pairs.
    assert json.loads((directory / "distance.json").read_text())


@pytest.mark.parametrize("name", ["habitats", "ancestral"])
def test_figure_replay_and_previews(cli_doc_workflows, name):
    """Previews match guide outputs; replay preserves SVG structure and geometry."""
    import toyplot.svg

    workdir, _ = cli_doc_workflows
    directory = workdir / "cli-figures"
    spec = json.loads((directory / f"{name}.json").read_text())
    original = toytree.tree(
        directory / ("annotated.nwk" if name == "habitats" else "ancestral.nwk")
    )
    embedded = toytree.tree(spec["tree"])
    assert embedded.feature_metadata == original.feature_metadata
    assert embedded.get_tip_labels() == original.get_tip_labels()
    assert [layer["method"] for layer in spec["layers"]] == [
        "tip-tiles" if name == "habitats" else "node-pies",
        "legend",
    ]
    canvas, *_ = execute_spec(spec)
    expected = normalize_svg(
        ET.tostring(toyplot.svg.render(canvas), encoding="unicode")
    )
    graphic = normalize_svg((directory / f"{name}.svg").read_text())
    assert ET.tostring(ET.fromstring(graphic)) == ET.tostring(ET.fromstring(expected))
    preview = (DOCS / "cli-assets" / f"{name}.svg").read_text()
    assert _canonical_preview_svg(preview) == _canonical_preview_svg(graphic)
    if name == "habitats":
        assert (directory / "habitats.pdf").read_bytes().startswith(b"%PDF")


def test_all_workflows_produce_expected_artifacts(cli_doc_workflows):
    """Exercise interval/path layers, passthrough, batches, and starter examples."""
    workdir, outputs = cli_doc_workflows
    for page, filenames in {
        "command-line": ("tree.svg", "rooted.nwk"),
        "cli-trees": ("subset.svg", "renamed.nwk", "inspected.svg", "rates.svg"),
        "cli-figures": (
            "tree.svg",
            "intervals.svg",
            "paths.svg",
            "selected.svg",
            "selected-tip.svg",
        ),
        "cli-for-agents": tuple(
            f"runs/tree-{seed}.{ext}"
            for seed in (101, 102, 103)
            for ext in ("nwk", "svg")
        ),
    }.items():
        for filename in filenames:
            path = workdir / page / filename
            assert path.stat().st_size > 0
            if path.suffix == ".svg":
                assert ET.parse(path).getroot().tag.endswith("svg")
    preview = next(
        result
        for script, result in zip(blocks("cli-trees"), outputs["cli-trees"])
        if "--pass-through" in script
    )
    assert not preview.stdout
    assert "forest" in preview.stderr and "sample_id" in preview.stderr
    renamed = toytree.tree(workdir / "cli-trees" / "renamed.nwk")
    assert set(renamed.get_tip_labels()) == {f"species_{tip}" for tip in "abcd"}
    topology = (workdir / "cli-trees" / "topology.nwk").read_text()
    assert ":" not in topology and "[" not in topology
    assert not re.search(r"\)\d", topology)
    assert not blocks("cli-pipelines")  # Routing page, not duplicated workflows.
    assert set(outputs) == set(PAGES)


def test_collapse_workflow_preserves_paths_and_exports_plain_newick(cli_doc_workflows):
    """Run published collapse examples and compare their topology and data to Python."""
    from toytree.cli._node_data import portable_newick

    workdir, _ = cli_doc_workflows
    directory = workdir / "cli-trees"
    tree = toytree.tree(directory / "annotated.nwk")
    expected = tree.mod.collapse_nodes(min_support=90, min_dist=None)
    result = toytree.tree(directory / "collapsed.nwk")
    assert portable_newick(result) == portable_newick(expected)
    assert result.get_tip_labels() == tree.get_tip_labels()
    assert result.nnodes < tree.nnodes
    assert (directory / "collapsed.svg").is_file()
    plain = (directory / "collapsed-plain.nwk").read_text()
    assert "TOYTREE" not in plain
    assert toytree.tree(plain).nnodes == result.nnodes
    selected = toytree.tree(directory / "selected-collapsed.nwk")
    assert portable_newick(selected) == portable_newick(
        tree.mod.collapse_nodes(8, 9, min_support=None, min_dist=None)
    )


def test_prune_workflows_keep_drop_and_extract(cli_doc_workflows):
    """Published modes agree with public APIs and preserve retained tree data."""
    from toytree.cli._node_data import portable_newick

    workdir, _ = cli_doc_workflows
    directory = workdir / "cli-trees"
    tree = toytree.tree(directory / "annotated.nwk")
    for filename, expected in (
        ("kept.nwk", tree.mod.prune("a", "c")),
        ("clade.nwk", tree.mod.extract_subtree("a", "c")),
        (
            "root-retained.nwk",
            tree.mod.prune("a", "c", require_root=True, include_stem=True),
        ),
    ):
        result = toytree.tree(directory / filename)
        assert portable_newick(result) == portable_newick(expected)
    assert toytree.tree(directory / "kept.nwk").get_tip_labels() == ["a", "c"]
    assert toytree.tree(directory / "clade.nwk").get_tip_labels() == list("abcd")
    plain = (directory / "dropped-plain.nwk").read_text()
    assert "TOYTREE" not in plain
    assert toytree.tree(plain).get_tip_labels() == list("abcd")
    assert ET.parse(directory / "clade.svg").getroot().tag.endswith("svg")


def test_consensus_workflow_outputs(cli_doc_workflows):
    """The collection workflow produces support, strict splits, and age summaries."""
    workdir, _ = cli_doc_workflows
    folder = workdir / "cli-analysis"
    inferred = toytree.tree(folder / "consensus.nwk")
    mapped = toytree.tree(folder / "supported.nwk")
    strict = toytree.tree(folder / "strict.nwk")
    heights = toytree.tree(folder / "height-summary.nwk")
    assert inferred.get_mrca_node("a", "b").support == 2 / 3
    assert mapped.get_mrca_node("c", "d").support == 2 / 3
    assert strict.nnodes == strict.ntips + 1
    assert "TOYTREE" not in (folder / "strict.nwk").read_text()
    assert heights.is_rooted()
    assert heights[-1].height == 3
    assert heights[-1].height_mean == pytest.approx(11 / 3)
    assert heights[-1].height_count == 3
    assert "<svg" in (folder / "consensus.svg").read_text()


def test_simulation_workflow_retains_category_metadata(cli_doc_workflows):
    """Published prefixes retain integer categories and owned simulation records."""
    workdir, outputs = cli_doc_workflows
    directory = workdir / "cli-trees"
    tree = toytree.tree(directory / "trial.nwk")
    times = toytree.tree(directory / "times.nwk")
    metadata = tree.feature_metadata["trial_rate_category"]
    assert metadata["association"] == "edge"
    assert metadata["type"] == "categorical"
    assert metadata["state_labels"] == (0, 1)
    assert metadata["notes"]["category_rates"] == [0.005, 0.02]
    for node in tree:
        assert node.trial_time == times[node.idx].dist
        assert node.dist == node.trial_time * node.trial_rate
    example = next(
        result
        for script, result in zip(blocks("cli-trees"), outputs["cli-trees"])
        if "--prefix trial" in script
    )
    assert '"schema_version": 1' in example.stdout
    assert '"method": "simulate-branch-rates"' in example.stdout
