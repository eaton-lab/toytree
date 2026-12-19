"""Format syntax must be independent of whether a feature has observations."""

import pytest

import toytree
from toytree.utils import TreeNodeError
from toytree.utils.src.ascii_unicode import get_ascii_or_unicode
from toytree.utils.src.view_validation import (
    parse_feature_predicate,
    validate_view_format,
)


@pytest.mark.parametrize(
    "fmt",
    [
        "{",
        "}",
        "{1}",
        "{name}",
        "{} {}",
        "{}{0}",
        "{0!x}",
        "{0[}",
        "{0:{1}}",
        "{0:{0:{0}}}",
    ],
)
@pytest.mark.parametrize("mode", ["column", "label", "tuple"])
def test_missing_values_do_not_hide_bad_format_syntax(fmt, mode):
    """Validate field syntax even when every displayed value is missing."""
    tree = toytree.tree("(a,b);").set_node_data("X", {0: None})
    options = (
        {"features": ["X"], "feature_formats": {"X": fmt}}
        if mode == "column"
        else (
            {"tip_labels": "X", "tip_labels_format": fmt}
            if mode == "label"
            else {"tip_labels": ("X", fmt)}
        )
    )
    with pytest.raises(TreeNodeError, match="format"):
        get_ascii_or_unicode(tree, **options)


@pytest.mark.parametrize(
    "value,fmt",
    [
        (1.25, "{:.2f}"),
        (1, "{{{0:03d}}}"),
        ("a", "{0!r} {0!s}"),
        ([1, 2], "{0[1]}"),
        ({"a": "yes"}, "{0[a]}"),
        ("abc", "{0.__class__.__name__}"),
        (2, "{0:0{0}d}"),
        ("a", "constant"),
        ("x", ""),
    ],
)
def test_valid_one_value_formats(value, fmt):
    """Preserve valid formats, including indexing and nested specifications."""
    validate_view_format(fmt)
    tree = toytree.tree("(a,b);").set_node_data("X", {0: value})
    text = get_ascii_or_unicode(tree, tip_labels=("X", fmt))
    assert fmt.format(value) in text


def test_callable_and_value_dependent_formats():
    """Skip missing values while checking formats on observed values."""
    tree = toytree.tree("(a,b);").set_node_data("X", {0: None})

    def fail(value):
        pytest.fail("missing data invoked formatter")

    get_ascii_or_unicode(tree, tip_labels=("X", fail))
    # Syntax alone cannot assume a dtype or evaluate attribute/index lookups.
    get_ascii_or_unicode(tree, tip_labels=("X", "{0[0]:.2f}"))
    tree[0].X = "abc"
    with pytest.raises(TreeNodeError, match="feature 'X' at node 0"):
        get_ascii_or_unicode(tree, tip_labels=("X", "{:.2f}"))


@pytest.mark.parametrize("query", ["X==2", "X= ", "X=[1]", 'X="oops', "X>null"])
def test_predicate_parser_and_public_renderer_share_errors(query):
    """Use the same syntax errors before and after a tree is available."""
    with pytest.raises(TreeNodeError) as parsed:
        parse_feature_predicate(query)
    with pytest.raises(TreeNodeError) as rendered:
        get_ascii_or_unicode(toytree.tree("(a,b);"), heavy=query)
    assert str(parsed.value) == str(rendered.value)
