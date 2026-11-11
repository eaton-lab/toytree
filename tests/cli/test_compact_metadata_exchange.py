"""Exchange the current metadata format across actual CLI processes and APIs."""

import io
import json

import pytest
from test_metadata_transport_policy import assert_tree, cli

import toytree
from toytree.cli._node_data import portable_newick
from toytree.cli.cli_figure import validate_spec


@pytest.mark.parametrize("named", [False, True])
@pytest.mark.parametrize("route", ["stdin", "file"])
def test_current_format_command_chain(tmp_path, named, route):
    """Each reader receives exactly the preceding producer's current output."""
    expected = toytree.tree("((a:1,b:1):1,(c:1,d:1):1):0;")
    if named:
        expected = expected.set_node_data("name", {4: "Inner", 5: "Other", 6: "Root"})
    expected[4].support, expected[5].support = 91.25, 99.5
    expected[0].support = -0.0
    expected[0].sparse, expected[1].sparse = "001", None
    expected[-1].nested = {"z": (2**100 + 1, -0.0, None), "a": []}
    expected = expected.set_node_data(
        "p",
        default=(0.25, 0.75),
        metadata={
            "state_labels": ["wet", "dry"],
            "type": "probabilities",
            "notes": {"source": "test"},
        },
    )
    expected = expected.set_node_data(
        "rate",
        default=0.125,
        metadata={"association": "edge", "notes": {"units": "per time"}},
    )
    payload = portable_newick(expected).encode()
    assert (b"[&name=" in payload) == named
    table = tmp_path / "traits.tsv"
    table.write_text("name\thabitat\na\twet\nb\tdry\nc\twet\nd\tdry\n")

    def step(args, before):
        if route == "file":
            source = tmp_path / "input.tree"
            source.write_bytes(before)
            args = [*args, "-i", str(source)]
            before = None
        result = cli(args, before)
        assert result.returncode == 0, result.stderr.decode()
        return result.stdout

    expected = expected.load_data(io.StringIO(table.read_text()), format="table")
    payload = step(["load-data", "--table", str(table)], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    expected = expected.set_node_data(
        "habitat",
        metadata={"type": "categorical", "state_labels": ["wet", "dry"]},
        metadata_mode="update",
    )
    payload = step(
        [
            "set-data",
            "-f",
            "habitat",
            "--type",
            "categorical",
            "--state-labels",
            "wet",
            "dry",
        ],
        payload,
    )
    assert_tree(toytree.tree(payload.decode()), expected)

    expected = toytree.rtree.simulate_branch_rates(
        expected, model="strict", mean_rate=0.01, prefix="simulated"
    )
    payload = step(
        [
            "rtree",
            "simulate-branch-rates",
            "--model",
            "strict",
            "--mean-rate",
            "0.01",
            "--prefix",
            "simulated",
        ],
        payload,
    )
    assert_tree(toytree.tree(payload.decode()), expected)

    # Simulation must not replace the independently supplied rate or its units.
    assert expected.feature_metadata["rate"]["notes"]["units"] == "per time"
    assert all(node.rate == 0.125 and node.simulated_rate == 0.01 for node in expected)

    expected = expected.root("a")
    payload = step(["root", "outgroup", "-n", "a"], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    expected = expected.relabel(fn=lambda name: "sample_" + name)
    payload = step(["relabel", "--prepend", "sample_"], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    payload = step(
        [
            "view",
            "--pass-through",
            "--features",
            "idx",
            "habitat",
            "--ladderize",
            "--heavy",
            "support>90",
        ],
        payload,
    )
    assert_tree(toytree.tree(payload.decode()), expected)

    # Text -> metadata -> metadata-containing NEXUS -> compact Newick.
    metadata = step(["io"], payload)
    nexus = step(["io", "--include-metadata", "--nexus"], metadata)
    assert_tree(toytree.tree(nexus.decode()), expected)
    payload = step(["io", "--include-metadata"], nexus)
    assert_tree(toytree.tree(payload.decode()), expected)

    expected = expected.mod.prune("sample_a", "sample_b", "sample_c")
    payload = step(["prune", "-n", "sample_a", "sample_b", "sample_c"], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    expected = expected.mod.edges_extend_tips_to_align()
    payload = step(["make-ultrametric", "--method", "extend"], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    record = step(["get-data", "--json"], payload)
    datafile = tmp_path / "data.json"
    datafile.write_bytes(record)
    payload = step(["load-data", "--from-json", str(datafile)], payload)
    assert_tree(toytree.tree(payload.decode()), expected)

    spec_bytes = step(
        ["draw", "--spec", "--node-labels", "name", "--edge-labels", "support"], payload
    )
    spec = json.loads(spec_bytes)
    assert_tree(toytree.tree(spec["tree"]), expected)
    original_tree = spec["tree"]
    for args in [
        ["annotate", "tip-tiles", "--color-feature", "habitat", "--id", "habitats"],
        ["annotate", "legend", "--source", "habitats"],
    ]:
        result = cli(args, spec_bytes)
        assert result.returncode == 0, result.stderr.decode()
        spec_bytes = result.stdout
        assert json.loads(spec_bytes)["tree"] == original_tree
    validate_spec(json.loads(spec_bytes))
    result = cli(["render", "-f", "svg"], spec_bytes)
    assert result.returncode == 0, result.stderr.decode()
    assert b"<svg" in result.stdout


def test_ancestral_result_bundle_and_consumers_exchange(tmp_path):
    """Inference trees, saved bundles, viewing, getters and plots share one format."""
    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    tree = tree.set_node_data(
        "X",
        {0: "wet", 1: "dry", 2: "wet", 3: "dry"},
        metadata={"state_labels": ["wet", "dry"], "type": "categorical"},
    )
    bundle = tmp_path / "results"
    result = cli(
        [
            "anc-state",
            "ctmc",
            "--feature",
            "X",
            "--nstates",
            "2",
            "--model",
            "ER",
            "--results-dir",
            str(bundle),
        ],
        portable_newick(tree).encode(),
    )
    assert result.returncode == 0, result.stderr.decode()
    reconstructed = toytree.tree(result.stdout.decode())
    assert_tree(toytree.tree(bundle / "tree.nwk"), reconstructed)
    assert reconstructed.feature_metadata["X_anc_posterior"]["state_labels"] == (
        "wet",
        "dry",
    )
    viewed = cli(["view", "--pass-through", "--features", "X", "X_anc"], result.stdout)
    assert viewed.returncode == 0, viewed.stderr.decode()
    assert_tree(toytree.tree(viewed.stdout.decode()), reconstructed)
    inspected = cli(["get-data", "-f", "X_anc_posterior", "--long"], viewed.stdout)
    assert inspected.returncode == 0, inspected.stderr.decode()
    assert b"wet" in inspected.stdout and b"dry" in inspected.stdout
    graphic = cli(["draw", "-f", "svg", "--node-labels", "X_anc"], viewed.stdout)
    assert graphic.returncode == 0, graphic.stderr.decode()
    assert b"<svg" in graphic.stdout
