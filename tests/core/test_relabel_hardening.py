# ruff: noqa: D103
"""Transactional relabeling, mapping parsing, and scientific data retention."""

import pytest

import toytree


def fixture():
    tree = toytree.tree("((a:1,b:2)AB:3,c:4)R:5;", internal_labels="name")
    tree = tree.set_node_data(
        "group",
        {0: "x", 1: "y"},
        metadata={
            "type": "categorical",
            "state_labels": ["x", "y"],
            "notes": {"description": "labels"},
        },
    )
    return tree


def test_callback_failure_is_atomic():
    tree = fixture()
    before = tree.write(
        features=set(tree.features) - {"idx", "height"}, include_metadata=True
    )
    nodes = list(tree)

    def fn(name):
        if name == "b":
            raise ValueError("late failure")
        return name.upper()

    with pytest.raises(ValueError, match="late failure"):
        tree.relabel(fn=fn, inplace=True)
    assert (
        tree.write(
            features=set(tree.features) - {"idx", "height"}, include_metadata=True
        )
        == before
    )
    assert all(a is b for a, b in zip(nodes, tree))


@pytest.mark.parametrize(
    "kwargs",
    [
        {"delim": ""},
        {"delim_idxs": [0]},
        {"delim_join": "-"},
        {"delim": "|", "delim_idxs": [0.5]},
        {"tips_only": "false"},
        {"delim": "|", "delim_idxs": [True]},
        {"delim": "|", "delim_join": None},
        {"delim": "|", "delim_idxs": [2], "strict": True},
        {"fn": lambda name: "", "strict": True},
        {"imap": {"a": ""}, "strict": True},
        {"imap": {"a": "b"}, "require_unique": True},
    ],
)
def test_invalid_edits_leave_tree_unchanged(kwargs):
    tree = fixture()
    names = [n.name for n in tree]
    with pytest.raises((ValueError, toytree.utils.ToytreeError)):
        tree.relabel(inplace=True, **kwargs)
    assert [n.name for n in tree] == names


def test_mapping_scope_and_original_names():
    tree = fixture()
    result = tree.relabel(
        queries=[tree[0]], fn=str.upper, imap={"a": "alpha", "b": "beta"}
    )
    assert result.get_tip_labels() == ["alpha", "b", "c"]
    assert tree.get_tip_labels() == ["a", "b", "c"]


def test_quoted_tsv_and_duplicate_rows(tmp_path):
    path = tmp_path / "names.tsv"
    path.write_text('  # comment\tignored\n   \na\t"alpha\tone"\textra\nb\t001\n')
    result = fixture().relabel(imap=path)
    assert result.get_tip_labels() == ["alpha\tone", "001", "c"]
    path.write_text("a\tone\na\ttwo\n")
    with pytest.raises(toytree.utils.ToytreeError, match="Duplicate"):
        fixture().relabel(imap=path)
    path.write_text('a\t"unterminated\n')
    with pytest.raises(toytree.utils.ToytreeError, match="could not read"):
        fixture().relabel(imap=path)


def test_mapping_numeric_duplicate_and_empty_names():
    tree = toytree.tree("(001:1,a:1,a:1,:1);")
    result = tree.relabel(imap={"name:001": "number", "idx:1": "first", "3": "empty"})
    assert result.get_tip_labels() == ["number", "first", "a", "empty"]
    with pytest.raises(toytree.utils.ToytreeError, match="multiple tips"):
        tree.relabel(imap={"a": "ambiguous"})
    with pytest.raises(toytree.utils.ToytreeError, match="both matched"):
        tree.relabel(imap={"idx:0": "one", "name:001": "two"})


def test_metadata_validation_before_assignment():
    tree = toytree.tree("(a:1,b:1);")
    tree = tree.set_node_data(
        "name", {}, metadata={"type": "categorical", "state_labels": ["a", "b", ""]}
    )
    with pytest.raises(toytree.utils.ToytreeError):
        tree.relabel(fn=str.upper, inplace=True)
    assert tree.get_tip_labels() == ["a", "b"]


def test_retains_structure_and_metadata_across_cycles():
    tree = fixture().set_node_data(
        "posterior",
        {0: [0.25, 0.75]},
        metadata={"type": "probabilities", "state_labels": ["x", "y"]},
    )
    tree[1].sparse = {"tuple": (None, -0.0, 2**60)}
    result = tree.relabel(fn=str.upper, tips_only=False)
    for _ in range(2):
        result = toytree.tree(
            result.write(
                features=set(result.features) - {"idx", "height"}, include_metadata=True
            )
        )
        assert [n.name for n in result] == [n.name.upper() for n in tree]
        assert [n.dist for n in result] == [n.dist for n in tree]
        assert [tuple(c.idx for c in n.children) for n in result] == [
            tuple(c.idx for c in n.children) for n in tree
        ]
        assert result.feature_metadata == tree.feature_metadata
        assert result[0].posterior == [0.25, 0.75]
        assert result[1].sparse == tree[1].sparse
        assert not hasattr(result[0], "sparse")


def test_permissive_python_defaults_retained():
    tree = fixture()
    assert (
        tree.relabel(delim="-", delim_idxs=99).get_tip_labels() == tree.get_tip_labels()
    )
    assert tree.relabel(fn=lambda name: "").get_tip_labels() == tree.get_tip_labels()
