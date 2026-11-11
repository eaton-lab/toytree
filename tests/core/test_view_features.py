"""Typed selection, safe terminal geometry, and bounded viewer allocations."""

import io
import warnings

import numpy as np
import pandas as pd
import pytest
from wcwidth import wcswidth

import toytree
from toytree.data._src.predicates import compile_feature_predicate
from toytree.utils import TreeNodeError
from toytree.utils.src import ascii_unicode as renderer
from toytree.utils.src.terminal_text import safe_text


@pytest.fixture
def tree():
    """Return an asymmetric tree with stable original node indices."""
    return toytree.tree("((a:1,b:2):3,c:4);")


def test_sparse_and_container_columns(tree):
    """Raw values remain readable; absent and scalar missing cells are blank."""
    tree[0].X = "nan"
    tree[1].X = None
    tree[0].Y = [1, None, "001"]
    tree[1].Y = {"a": (1, 2)}
    text = renderer.get_ascii_or_unicode(tree, width=90, features=["X", "Y"])
    assert "nan" in text and "[1, None, '001']" in text
    assert "{'a': (1, 2)}" in text
    assert "None" not in renderer.get_ascii_or_unicode(tree, tip_labels="X")
    assert renderer.get_ascii_or_unicode(tree, tip_labels="X").count("nan") == 1


@pytest.mark.parametrize("value", [None, np.nan, pd.NA, pd.NaT])
def test_missing_label_values(tree, value):
    """Scalar missing sentinels use the requested replacement."""
    tree[0].X = value
    text = renderer.get_ascii_or_unicode(tree, tip_labels="X", missing="?")
    assert text.count("?") == 3


def test_exact_integer_and_typed_strings(tree):
    """Adjacent large integers and numeric-looking strings stay distinct."""
    tree[0].X, tree[1].X, tree[2].X = 2**53, 2**53 + 1, str(2**53)
    pred = compile_feature_predicate(tree, f"X={2**53 + 1}")
    assert [n.idx for n in tree if pred(n)] == [1]
    pred = compile_feature_predicate(tree, f"X>{2**53}")
    assert [n.idx for n in tree if pred(n)] == [1]
    tree[0].X = 10**400
    assert compile_feature_predicate(tree, f"X={10**400}")(tree[0])
    tree[0].X, tree[1].X = "001", "1"
    assert not compile_feature_predicate(tree, "X=1")(tree[1])
    assert compile_feature_predicate(tree, 'X="001"')(tree[0])


@pytest.mark.parametrize(
    "states,values,query,expected",
    [
        (["001", "1"], ["001", "1"], "X=001", [0]),
        ([1, 2], [1, 2], "X=1", [0]),
        ([1, 2], [1, 2], 'X="1"', []),
    ],
)
def test_declared_categorical_types(tree, states, values, query, expected):
    """Feature metadata resolves unquoted categorical label types."""
    tree = tree.set_node_data(
        "X",
        dict(enumerate(values)),
        metadata={"type": "categorical", "state_labels": states},
    )
    pred = compile_feature_predicate(tree, query)
    assert [n.idx for n in tree if pred(n)] == expected


@pytest.mark.parametrize(
    "expression,indices",
    [
        ("X=nan", [1, 2, 3, 4]),
        ("X=null", [1, 2, 3, 4]),
        ('X="nan"', [0]),
        ("X!=null", [0]),
        ("X>1", []),
    ],
)
def test_missing_predicates(tree, expression, indices):
    """Literal nan strings are not missing; missing numeric matches are false."""
    tree[0].X, tree[1].X, tree[2].X = "nan", None, np.nan
    pred = compile_feature_predicate(tree, expression)
    assert [n.idx for n in tree if pred(n)] == indices


@pytest.mark.parametrize(
    "query", ["typo>0", "name", "name>abc", "name=[1]", 'name="unfinished', "name>null"]
)
def test_single_tip_validates_queries(query):
    """Single-tip short paths must not bypass input validation."""
    with pytest.raises(TreeNodeError):
        renderer.get_ascii_or_unicode(toytree.tree("a;"), heavy=query)


@pytest.mark.parametrize("value", [[1, 2], {"x": 1}, np.array([1, 2])])
def test_container_predicate_error(tree, value):
    """Container features report an actionable error instead of truth ambiguity."""
    tree[0].X = value
    with pytest.raises(TreeNodeError, match="scalar feature"):
        renderer.get_ascii_or_unicode(tree, heavy="X=1")


def test_unknown_features_and_format_errors(tree):
    """Reject unknown features and identify failed formatting by node index."""
    for options in (
        {"features": ["unknown"]},
        {"tip_labels": "unknown"},
        {"features": ["idx"], "feature_formats": {"name": "{}"}},
    ):
        with pytest.raises(TreeNodeError):
            renderer.get_ascii_or_unicode(tree, **options)
    with pytest.raises(TreeNodeError, match="'name' at node 0"):
        renderer.get_ascii_or_unicode(
            tree, features=["name"], feature_formats={"name": "{:.2f}"}
        )
    with pytest.raises(TreeNodeError, match="'name' at node 0"):
        renderer.get_ascii_or_unicode(tree, tip_labels_format="{:.2f}")


def test_columns_width_alignment_and_formats(tree):
    """Wide and combining characters align using cells, not codepoints."""
    tree[0].name, tree[1].name, tree[2].name = "界", "e\u0301", "nan"
    text = renderer.get_ascii_or_unicode(
        tree,
        width=50,
        features=["idx", "dist"],
        feature_formats={"dist": "{:.2f}"},
        tip_labels_format="<{}>",
    )
    lines = text.splitlines()
    positions = []
    for row, idx in zip(lines[1::2], range(3)):
        assert f"{tree[idx].dist:.2f}" in row
        positions.append(wcswidth(row[: row.index(f"  {idx}  ")]))
    assert len(set(positions)) == 1
    assert "<界>" in text and "<e\u0301>" in text and "<nan>" in text
    assert max(map(wcswidth, lines)) <= 50


def test_hidden_labels_and_repeated_columns(tree):
    """Explicit columns survive hidden labels and are never silently deduplicated."""
    text = renderer.get_ascii_or_unicode(
        tree, tip_labels=False, features=["idx", "idx"]
    )
    assert text.splitlines()[0].split() == ["idx", "idx"]
    assert text.splitlines()[1].split()[-2:] == ["0", "0"]


def test_control_characters_escaped_before_layout(tree):
    """User strings cannot inject new lines, ANSI controls, or bidi overrides."""
    controls = "\n\t\r\x1b\x7f\x85\u202e\u2066\u2028"
    tree[0].name = "a" + controls
    text = renderer.get_ascii_or_unicode(tree, width=100)
    assert len(text.splitlines()) == 5
    assert safe_text(controls) in text
    assert "\x1b" not in text and "\u202e" not in text


def test_ladderize_selection_union_and_no_mutation(tree):
    """Original node identities select branches regardless of display order."""
    tree[0].name, tree[1].name = "2", "2"
    before = tree.write(include_metadata=True)
    text = renderer.get_ascii_or_unicode(
        tree,
        charset="ascii",
        ladderize=True,
        features=["idx"],
        highlight_nodes=["name:2"],
        heavy="idx=2",
    )
    tip_rows = text.splitlines()[1::2]
    assert [r.split()[-1] for r in tip_rows] == ["2", "0", "1"]
    assert all("=" in r for r in tip_rows)
    assert tree.write(include_metadata=True) == before
    for query in ["idx:0", "0", 0, "~^2$"]:
        assert "=" in renderer.get_ascii_or_unicode(tree, highlight_nodes=[query])


def test_root_warning_and_zero_match_success(tree):
    """Root highlighting is explanatory; valid empty predicates are harmless."""
    with pytest.warns(UserWarning, match="root has no incoming branch"):
        text = renderer.get_ascii_or_unicode(tree, highlight_nodes=["idx:4"])
    assert text == renderer.get_ascii_or_unicode(tree, heavy="idx=100")


def test_preflight_guard_before_grid_allocation(tree, monkeypatch):
    """Huge dimensions are rejected before either connection grid is built."""

    def forbidden(*args):
        pytest.fail("grid allocation reached")

    monkeypatch.setattr(renderer, "_build_connection_grids", forbidden)
    with pytest.raises(TreeNodeError, match="1,000,000 cells"):
        renderer.get_ascii_or_unicode(tree, width=1_000_000)
    tree[0].name = "x" * 300_000
    with pytest.raises(TreeNodeError, match="1,000,000 cells"):
        renderer.get_ascii_or_unicode(tree, width=10)


def test_deep_tree_guard_and_target_overflow():
    """Deep topology cannot bypass the cell budget or be silently truncated."""
    tree = toytree.rtree.imbtree(1000)
    with pytest.raises(TreeNodeError, match="Prune"):
        renderer.get_ascii_or_unicode(tree, width=80)
    small = toytree.rtree.imbtree(20)
    with pytest.warns(UserWarning, match="exceeding target width"):
        text = renderer.get_ascii_or_unicode(small, width=10)
    assert all(n.name in text for n in small[: small.ntips])


def test_python_view_keyword_options(tree):
    """The printing API forwards new keyword options and retains None return."""
    stream = io.StringIO()
    options = dict(
        features=["idx"],
        highlight_nodes=["idx:0"],
        feature_formats={"idx": "{:02d}"},
        tip_labels_format="[{}]",
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert tree.view(file=stream, **options) is None
    assert (
        stream.getvalue()
        == renderer.get_ascii_or_unicode(tree, charset="unicode", **options) + "\n"
    )


@pytest.mark.parametrize("value", [True, np.bool_(True)])
def test_boolean_predicates_remain_typed(tree, value):
    """Boolean features match Boolean operands without matching integers."""
    tree[0].X = value
    assert compile_feature_predicate(tree, "X=true")(tree[0])
    assert not compile_feature_predicate(tree, "X=1")(tree[0])
    assert not compile_feature_predicate(tree, "X>0")(tree[0])


@pytest.mark.parametrize("value", [float("inf"), float("-inf"), float("nan")])
def test_nonfinite_values_do_not_satisfy_numeric_predicates(tree, value):
    """Nonfinite operands are not interpreted as observed numeric measurements."""
    tree[0].X = value
    for query in ["X>0", "X<0", "X=0", "X!=0"]:
        assert not compile_feature_predicate(tree, query)(tree[0])


def test_single_tip_columns_and_literal_nan():
    """One-tip previews use the same column, missing, and label rules."""
    tree = toytree.tree("nan;")
    tree[0].X = None
    with pytest.warns(UserWarning, match="root has no incoming branch"):
        text = renderer.get_ascii_or_unicode(
            tree, features=["idx", "X"], missing="?", highlight_nodes=[0]
        )
    assert text == "     idx  X\nnan  0    ?"


def test_controls_in_features_headers_and_replacements(tree):
    """Feature names, values, formats, and missing replacements are escaped."""
    feature = "X\x1b[31m"
    setattr(tree[0], feature, "a\tvalue")
    text = renderer.get_ascii_or_unicode(
        tree,
        width=100,
        features=[feature],
        missing="?\n",
        feature_formats={feature: "{}\u202e"},
    )
    assert "\x1b" not in text and "\u202e" not in text
    assert r"X\x1b[31m" in text and r"a\tvalue\u202e" in text
    assert r"?\n" in text


def test_numpy_integer_comparison_does_not_promote_to_float(tree):
    """NumPy scalar promotion cannot erase the low bit of large integers."""
    tree[0].X = np.int64(2**53 + 1)
    assert not compile_feature_predicate(tree, f"X={float(2**53)}")(tree[0])
    assert compile_feature_predicate(tree, f"X>{float(2**53)}")(tree[0])


@pytest.mark.parametrize("expression", ["name==a", "idx!==0", "idx=>0"])
def test_invalid_operators_rejected(tree, expression):
    """Malformed operators cannot silently become string comparisons."""
    with pytest.raises(TreeNodeError, match="operator"):
        renderer.get_ascii_or_unicode(tree, heavy=expression)
