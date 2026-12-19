"""Complete inference JSON export without changing Python return behavior."""

import json

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.infer.src.workflows._result_json import _encode, write_result_json
from toytree.utils import ToytreeError


@pytest.fixture
def alignment():
    """Return informative named data for both workflows."""
    tree = toytree.tree("((a:.1,b:.12):.12,c:.2,d:.15);")
    return tree.pcm.simulate_sequence_alignment(
        500,
        seed=21,
        return_type="alignment",
    )


@pytest.mark.parametrize("method", ["distance", "likelihood"])
@pytest.mark.parametrize("full", [False, True])
def test_complete_export(tmp_path, alignment, method, full):
    """Export models, arrays, diagnostics and replicate trees for either return."""
    function = getattr(toytree.infer, f"infer_{method}_tree")
    options = {"distance_method": "likelihood"} if method == "distance" else {}
    path = tmp_path / "result.json"
    returned = function(
        alignment,
        model="K80",
        full=full,
        json_file=path if full else str(path),
        nreplicates=2,
        seed=4,
        **options,
    )
    saved = json.loads(path.read_text(), parse_constant=lambda x: pytest.fail(x))
    assert saved["schema_version"] == 1
    result = saved["result"]
    tree = returned["tree"] if full else returned
    assert isinstance(tree, toytree.ToyTree)
    assert result["tree"]["newick"] == tree.write(
        dist_formatter="%.17g",
        internal_labels=None,
    )
    assert result["tree"]["feature_metadata"] == _encode(tree.feature_metadata)
    assert len(result["tree"]["nodes"]) == tree.nnodes
    for record, node in zip(result["tree"]["nodes"], tree):
        assert record["features"]["dist"] == node.dist
        assert record["children"] == [c.idx for c in node.children]
        if np.isfinite(node.support):
            assert record["features"]["support"] == node.support
    assert len(result["bootstrap"]["trees"]) == 2
    assert result["bootstrap"]["replicates"]["__type__"] == "DataFrame"
    if method == "distance":
        assert result["diagnostics"]["observed"]["__type__"] == "DataFrame"
        fitted = result["model_estimation"]["fit"]["fitted_model"]
    else:
        fitted = result["fitted_model"]
        assert "summary" in result and "search" in result
    assert fitted["name"] == "K80"
    assert fitted["exchangeabilities"]["shape"] == [6]
    if full:
        assert result == _encode(returned)


@pytest.mark.parametrize("bad", [True, 3, {}, ""])
def test_invalid_path_before_inference(bad):
    """Reject invalid output types before consuming an alignment."""
    with pytest.raises(ToytreeError, match="json_file"):
        toytree.infer.infer_distance_tree(None, json_file=bad)


def test_path_validation_and_preservation(tmp_path, alignment):
    """Reject directories and retain an existing file on inference failure."""
    path = tmp_path / "result.json"
    path.write_text("original")
    for invalid in (tmp_path, tmp_path / "missing" / "result.json"):
        with pytest.raises(ToytreeError, match="json_file"):
            toytree.infer.infer_likelihood_tree(alignment, json_file=invalid)
    with pytest.raises(ToytreeError):
        toytree.infer.infer_likelihood_tree(
            alignment,
            model="invalid",
            json_file=path,
        )
    assert path.read_text() == "original"
    with pytest.raises(TypeError, match="Unsupported"):
        write_result_json(path, {"unsupported": object()})
    assert path.read_text() == "original"


def test_strict_special_values_and_random_state(tmp_path):
    """Keep nonfinite values distinct, table labels and reproducible RNG state."""
    path = tmp_path / "special.json"
    generator = np.random.default_rng(4)
    report = {
        "table": pd.DataFrame([[np.nan, np.inf]], index=["a"], columns=["x", "y"]),
        "series": pd.Series([pd.NA], name="missing", dtype="Int64"),
        "mixture": toytree.infer.SiteRateMixture.discrete_gamma(0.7),
        "seed": generator,
        "seed_sequence": np.random.SeedSequence(4),
    }
    state = repr(generator.bit_generator.state)
    write_result_json(path, report)
    saved = json.loads(path.read_text(), parse_constant=lambda x: pytest.fail(x))[
        "result"
    ]
    assert saved["table"]["index"] == ["a"]
    assert saved["table"]["data"][0] == [
        {"__type__": "float", "value": "nan"},
        {"__type__": "float", "value": "inf"},
    ]
    assert saved["mixture"]["alpha"] == 0.7
    assert repr(generator.bit_generator.state) == state


def test_disabled_export_does_not_serialize(monkeypatch, alignment):
    """Default calls do not incur JSON conversion."""
    from toytree.infer.src.workflows import _result_json

    def fail(value):
        pytest.fail("Unexpected serialization")

    monkeypatch.setattr(_result_json, "_encode", fail)
    for full in (False, True):
        result = toytree.infer.infer_distance_tree(alignment, full=full)
        assert isinstance(result, dict if full else toytree.ToyTree)


def test_incomplete_gamma_bootstrap_report(tmp_path, alignment):
    """Persist excluded replicates, fitted mixtures and undefined support."""
    path = tmp_path / "incomplete.json"
    with pytest.warns(UserWarning):
        toytree.infer.infer_likelihood_tree(
            alignment,
            model="K80+G",
            nreplicates=1,
            seed=5,
            search_kwargs={"max_cycles": 0},
            on_failure="report",
            full=True,
            json_file=path,
        )
    result = json.loads(path.read_text())["result"]
    assert result["rate_mixture"]["__type__"] == "SiteRateMixture"
    assert not result["summary"]["search_complete"]
    assert result["bootstrap"]["n_failed"] == 1
    assert result["bootstrap"]["trees"] == []
    assert result["bootstrap"]["searches"][0]["tree"]["__type__"] == "ToyTree"
    assert result["bootstrap"]["replicates"]["data"][0][2]


def test_interrupted_write_is_atomic(tmp_path, monkeypatch):
    """A write failure preserves an existing destination and removes temp files."""
    from toytree.infer.src.workflows import _result_json

    path = tmp_path / "result.json"
    path.write_text("original")

    def fail(payload, stream, **kwargs):
        stream.write("partial")
        raise OSError("injected write failure")

    monkeypatch.setattr(_result_json.json, "dump", fail)
    with pytest.raises(OSError, match="injected"):
        write_result_json(path, {"value": 3})
    assert path.read_text() == "original"
    assert list(tmp_path.iterdir()) == [path]
