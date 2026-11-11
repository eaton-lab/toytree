"""Alignment ownership, native file dialects, and numerical interoperability."""

import io
import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError

FORMATS = [
    "fasta",
    "phylip-sequential",
    "phylip-interleaved",
    "phylip-relaxed-sequential",
    "phylip-relaxed-interleaved",
]


def test_inputs_and_independent_ownership():
    """Construct from each input type without mutable aliases."""
    rows = {"a": "aCgTrY-n?.", "b": "ACGTNN-n?."}
    expected = {k: v.upper() for k, v in rows.items()}
    a = toytree.Alignment(rows)
    assert a.to_dict() == expected and a.nbytes == 20 and a.shape == (2, 10)
    assert a.names == ("a", "b") and a.descriptions == ("", "")
    for x in [
        toytree.Alignment(a),
        toytree.Alignment(a.to_dataframe()),
        toytree.Alignment(a.to_numpy(), names=a.names),
    ]:
        assert x.to_dict() == expected
    raw = a.to_numpy()
    raw[:] = b"T"
    assert a.to_dict() == expected
    df = a.to_dataframe()
    df.iloc[:, :] = "G"
    assert a.to_dict() == expected
    with pytest.raises(ValueError):
        a._data.setflags(write=True)
    with pytest.raises(AttributeError):
        a.names = ("z", "y")
    with pytest.raises(TypeError):
        a.descriptions[0] = "new"
    assert toytree.Alignment(np.array([list("AC"), list("GT")])).names == ("0", "1")


@pytest.mark.parametrize(
    "data,names",
    [
        ({"a": "A", "b": "AA"}, None),
        ({}, None),
        ({"a": ""}, None),
        ({"a": "U"}, None),
        ({"a": "é"}, None),
        ({"a": "A X"}, None),
        ({"a": "A"}, {"x"}),
        ({1: "AC", "1": "AC"}, None),
        ({"": "AC"}, None),
        ({None: "AC"}, None),
        (np.array([["AA", "C"]]), None),
        (np.array([[1, 2]]), None),
        (np.array([list("AC")]), ["a", "b"]),
        (pd.DataFrame([list("AC")]), ["x"]),
        (np.array([list("AC"), list("AC")]), ["x", "x"]),
    ],
)
def test_invalid_inputs(data, names):
    """Reject malformed symbols, shapes, and ambiguous labels."""
    with pytest.raises(ToytreeError):
        toytree.Alignment(data, names=names)


def test_selection_and_metadata():
    """Keep row order, descriptions, and repeated bootstrap columns."""
    a = toytree.Alignment.from_string(">a alpha\nACGT\n>b beta\nTGCA\n>c gamma\nAAAA\n")
    b = a.select_taxa(["c", "a"]).select_sites([3, 0, 0])
    assert b.names == ("c", "a") and b.descriptions == ("gamma", "alpha")
    assert b.to_dict() == {"c": "AAA", "a": "TAA"}
    assert a.select_sites(slice(None, None, -1)).get_sequence("a") == "TGCA"
    assert a.select_sites([True, False, True, False]).get_sequence("a") == "AG"
    assert list(a.iter_sequences()) == list(a.to_dict().items())
    for names in [[], ["a", "a"], ["unknown"]]:
        with pytest.raises(ToytreeError):
            a.select_taxa(names)
    for sites in [
        [],
        [0.5],
        [[1]],
        [False] * 4,
        [True],
        [4],
        [-5],
        slice(0, 0),
        slice(None, None, 0),
    ]:
        with pytest.raises(ToytreeError):
            a.select_sites(sites)
    with pytest.raises(ToytreeError):
        a.get_sequence("unknown")


@pytest.mark.parametrize("format", FORMATS)
def test_roundtrip_all_dialects(format, tmp_path):
    """Roundtrip multiple sequence blocks through text, paths, gzip and handles."""
    a = toytree.Alignment(
        {"long-name": "ACGTRYSWKMBDHVN-?" * 9, "b": "TGCAYRSWMKVHDBN?-" * 9}
    )
    text = a.write(format=format)
    b = toytree.Alignment.from_string(text, format=format)
    assert b.to_dict() == a.to_dict()
    handle = io.StringIO()
    assert a.write(handle, format=format) is None
    assert not handle.closed
    handle.seek(0)
    assert toytree.io.read_alignment(handle, format=format).to_dict() == a.to_dict()
    for suffix in [".txt", ".txt.gz"]:
        path = tmp_path / ("alignment" + suffix)
        a.write(path, format=format)
        assert toytree.io.read_alignment(path, format=format).to_dict() == a.to_dict()
    # Parsing foreign hand-written formatting must not rely on our writer.
    if format == "fasta":
        foreign = ">a desc\r\nac gt\r\n>b other\r\nTG\r\nCA\r\n"
    elif format == "phylip-sequential":
        foreign = "2 4\na         AC\nGT\nb         TG\nCA\n"
    elif format == "phylip-interleaved":
        foreign = "2 4\na         AC\nb         TG\n\nGT\nCA\n"
    elif format == "phylip-relaxed-sequential":
        foreign = "2 4\na AC\nGT\nb TG\nCA\n"
    else:
        foreign = "2 4\na AC\nb TG\n\nGT\nCA\n"
    assert toytree.Alignment.from_string(foreign, format=format).to_dict() == {
        "a": "ACGT",
        "b": "TGCA",
    }


def test_fasta_headers_and_detection():
    """Retain descriptions while making label extraction explicit."""
    text = "\n>a some words <tag>\nacgt\n>b second\nACGT\n"
    a = toytree.io.read_alignment(io.StringIO(text))
    assert a.descriptions == ("some words <tag>", "second")
    assert toytree.Alignment.from_string(a.write()).descriptions == a.descriptions
    with pytest.raises(ToytreeError):
        toytree.io.read_alignment(io.StringIO("2 4\na ACGT\nb ACGT"))
    with pytest.raises(ToytreeError):
        toytree.io.read_alignment(io.BytesIO(b">a\nAC"))
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string(">a first\nAC\n>a second\nAC")
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string(">\nAC")
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string("ACGT\n>a\nACGT")
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string(">a\nAC\n>b\nA")
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string(" \n\n")


@pytest.mark.parametrize(
    "text",
    [
        "2 4\na AC\nb TG\nGT\n",
        "2 4\na ACGT\nb ACGT\n2 4\nx ACGT\ny ACGT",
        "2 4\na ACGT\nb AC.T",
        "2 4\na AC\nb ACG\nGT\nT",
        "2 4\na ACGTT\nb ACGTT",
        "2 4 extra\na ACGT\nb ACGT",
        "0 4\n",
        "1 0\n",
        "2 4\na ACGT\na ACGT",
        "2 4\na A1GT\nb ACGT",
    ],
)
def test_malformed_phylip(text):
    """Reject dimensions, blocks, extra datasets and unsupported shorthand."""
    with pytest.raises(ToytreeError):
        toytree.Alignment.from_string(text, format="phylip-relaxed-interleaved")


def test_writer_rejects_loss_before_open(tmp_path):
    """Never truncate labels or reinterpret dot shorthand."""
    path = tmp_path / "keep.phy"
    path.write_text("keep")
    for name, seq in [("abcdefghijk", "AC"), ("a", "A."), (" café", "AC")]:
        a = toytree.Alignment({name: seq})
        with pytest.raises(ToytreeError):
            a.write(path, format="phylip-sequential")
        assert path.read_text() == "keep"
    a = toytree.Alignment({"a b": "AC"})
    with pytest.raises(ToytreeError):
        a.write(format="fasta")
    with pytest.raises(ToytreeError):
        a.write(format="phylip-relaxed-sequential")
    assert toytree.Alignment.from_string(
        a.write(format="phylip-sequential"), format="phylip-sequential"
    ).names == ("a b",)


def test_bounded_safe_representations(monkeypatch):
    """Rendering must only inspect the bounded excerpt, without conversions."""
    a = toytree.Alignment(
        {"<script>": "A" * 10000, **{f"t{i}": "N" * 10000 for i in range(20)}}
    )

    def forbidden(*args, **kwargs):
        raise AssertionError("Full conversion during repr")

    monkeypatch.setattr(toytree.Alignment, "to_numpy", forbidden)
    monkeypatch.setattr(toytree.Alignment, "to_dataframe", forbidden)
    monkeypatch.setattr(toytree.Alignment, "iter_sequences", forbidden)
    text = repr(a)
    html = a._repr_html_()
    assert len(text) < 1200 and len(html) < 30000
    assert "<script>" not in html and "&lt;script&gt;" in html
    assert "13 rows omitted" in html and "9970" in html
    assert toytree.Alignment({"a": "N"}).shape == (1, 1)














def test_html_background_palette_and_spacers():
    """A bounded preview uses readable cell backgrounds and three-dot spacers."""
    a = toytree.Alignment({str(i): "ACGTRN-?." * 10 for i in range(10)})
    html = a._repr_html_()
    for color in ("#d8efd8", "#dceafb", "#fff0bf", "#f7dada", "#e9dff5", "#eeeeee"):
        assert f"background:{color}" in html
    assert 'class="tt-spacer" style="width:3ch">...</span>' in html
    assert "font-size:14px;line-height:1.15;color:black" in html
    assert "padding:4px" not in html
    assert "... 2 rows omitted ..." in html


def test_consensus_differences_preserve_observations():
    """Matches become dots in previews, while exports retain every observation."""
    source = {"a": "ACGT", "b": "ACCT", "c": "TCGT"}
    a = toytree.Alignment(source)
    before = a.write()
    lines = repr(a).splitlines()
    assert lines[3].split() == ["consensus", "ACGT"]
    assert lines[4].split() == ["a", "...."]
    assert lines[5].split() == ["b", "..C."]
    assert lines[6].split() == ["c", "T..."]
    html = a._repr_html_()
    assert 'title="Observed: A">.</span>' in html
    assert 'class="tt-C" title="Observed: C">C</span>' in html
    assert "font-style:italic;color:#666" in html
    assert a.to_dict() == source and a.write() == before


def test_consensus_uses_hidden_rows_and_fixed_ties():
    """All rows count; ties follow symbol order independently of row order."""
    data = {f"t{i}": "C" if 4 <= i < 13 else "A" for i in range(17)}
    a = toytree.Alignment(data)
    assert repr(a).splitlines()[3].split() == ["consensus", "C"]
    assert 'class="tt-C" title="Consensus: C">C</span>' in a._repr_html_()
    for values in ({"a": "TR?.", "b": "AYN-"}, {"b": "AYN-", "a": "TR?."}):
        assert repr(toytree.Alignment(values)).splitlines()[3].split() == [
            "consensus",
            "ARN-",
        ]


def test_single_sequence_and_missing_dot_tooltips():
    """A literal missing dot is distinguishable from presentation dots in HTML."""
    a = toytree.Alignment({"a": "ACGTRN-?."})
    assert repr(a).splitlines()[4].split() == ["a", "." * 9]
    assert 'title="Observed: . (missing symbol)">.</span>' in a._repr_html_()
    b = toytree.Alignment({"a": "A", "b": "."})
    assert (
        'class="tt-missing" title="Observed: . (missing symbol)">.</span>'
        in b._repr_html_()
    )


@pytest.mark.parametrize(
    "nsites, expected", [(1, "0–0"), (5, "0–4"), (60, "0–59"), (61, "0–29 ... 31–60")]
)
def test_zero_based_preview_ranges(nsites, expected):
    """Display coordinates agree with Python selection within each Alignment."""
    a = toytree.Alignment({"a": "A" * nsites})
    assert f"Sites (0-based): {expected}" in repr(a)
    assert f"Sites (0-based): {expected}" in a._repr_html_()
    selected = toytree.Alignment({"a": "ACGTACGT"}).select_sites(slice(0, 5))
    assert selected.get_sequence("a") == "ACGTA"
    assert "Sites (0-based): 0–4" in repr(selected)
    offset = toytree.Alignment({"a": "ACGTACGT"}).select_sites(slice(3, 8))
    assert "Sites (0-based): 0–4" in repr(offset)


def test_consensus_only_counts_displayed_columns(monkeypatch):
    """Consensus scans all taxa but never processes the omitted middle columns."""
    a = toytree.Alignment({"a": "A" * 10000, "b": "C" * 10000})
    original = np.bincount
    sizes = []

    def counted(values, **kwargs):
        sizes.append(len(values))
        return original(values, **kwargs)

    monkeypatch.setattr(np, "bincount", counted)
    a._repr_html_()
    assert sizes == [2] * 60
