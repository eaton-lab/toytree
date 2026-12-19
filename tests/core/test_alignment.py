"""Alignment ownership, native file dialects, and numerical interoperability."""

import io
import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.infer.src.distance.sequence_distance import _alignment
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


@pytest.mark.parametrize("ambiguity", ["missing", "fractional"])
def test_byte_lookup_matches_legacy(ambiguity):
    """Preserve all existing observation codes, including every partial symbol."""
    x = {"a": "acgtryswkmbdhvn-?.", "b": "T" * 18}
    # Match row lengths and retain each observation policy independently.
    x["b"] = "T" * len(x["a"])
    old, names = _alignment(x, ambiguity)
    new, newnames = _alignment(toytree.Alignment(x), ambiguity)
    np.testing.assert_array_equal(old, new)
    assert names == newnames


def test_all_sequence_methods_and_simulation():
    """Compare the complete numerical pipeline and preserve simulated ancestors."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    original = toytree.pcm.simulate_sequence_alignment(
        tree, 1000, seed=3, full=True, return_type="dict"
    )
    compact = toytree.pcm.simulate_sequence_alignment(
        tree, 1000, seed=3, full=True, return_type="alignment"
    )
    a = compact["alignment"]
    assert a.to_dict() == original["alignment"]
    pd.testing.assert_frame_equal(
        compact["ancestral_sequences"], original["ancestral_sequences"]
    )
    for method in [
        toytree.infer.sequence_distance_matrix,
        toytree.infer.sequence_distance_matrix_ml,
    ]:
        pd.testing.assert_frame_equal(method(a), method(a.to_dict()))
    for method in [
        toytree.infer.sequence_tree_loglikelihood,
        toytree.infer.fit_sequence_tree,
    ]:
        x = method(tree, a, full=True)
        y = method(tree, a.to_dict(), full=True)
        assert x["log_likelihood"] == y["log_likelihood"]
    with pytest.raises(ToytreeError):
        toytree.pcm.simulate_sequence_alignment(tree, return_type="other")


def test_bootstrap_seeded_legacy_equivalence():
    """Reproduce the previous dictionary resampling procedure independently."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    source = toytree.pcm.simulate_sequence_alignment(
        tree, 150, seed=4, return_type="dict"
    )
    rng = np.random.default_rng(17)
    expected = []
    for _ in range(8):
        cols = rng.integers(0, 150, size=150)
        sampled = {
            name: "".join(sequence[i] for i in cols)
            for name, sequence in source.items()
        }
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            matrix = toytree.infer.sequence_distance_matrix(sampled)
            expected.append(toytree.infer.matrix_to_bionj(matrix))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.bootstrap_distance_tree(
            toytree.Alignment(source), nreplicates=8, seed=17
        )
    assert result["n_successful"] == 8 and result["support_denominator"] == 8
    assert [t.write() for t in expected] == [t.write() for t in result["trees"]]


@pytest.mark.parametrize("model", ["p", "JC69", "K80", "F81", "TN93"])
@pytest.mark.parametrize("deletion", ["pairwise", "complete"])
@pytest.mark.parametrize("ambiguity", ["missing", "fractional"])
def test_distance_policy_equivalence(model, deletion, ambiguity):
    """Exercise all analytical models under both deletion and ambiguity policies."""
    data = {
        "a": "ACGT" * 20 + "R?-N",
        "b": "ACGT" * 19 + "AGGT" + "A?YN",
        "c": "ACGT" * 19 + "ACGA" + "G--N",
    }
    kwargs = dict(model=model, deletion=deletion, ambiguity=ambiguity, full=True)
    x = toytree.infer.sequence_distance_matrix(data, **kwargs)
    y = toytree.infer.sequence_distance_matrix(toytree.Alignment(data), **kwargs)
    for key, value in x.items():
        if isinstance(value, pd.DataFrame):
            pd.testing.assert_frame_equal(value, y[key])
        elif isinstance(value, np.ndarray):
            np.testing.assert_array_equal(value, y[key])
        else:
            assert value == y[key]


def test_bootstrap_failure_records_and_unsigned_indices():
    """Preserve failure accounting and reject unsigned overflow indices."""
    data = {"a": "ACGT", "b": "ACGN", "c": "ANGT"}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x = toytree.infer.bootstrap_distance_tree(
            data, nreplicates=30, seed=2, on_failure="report"
        )
        y = toytree.infer.bootstrap_distance_tree(
            toytree.Alignment(data), nreplicates=30, seed=2, on_failure="report"
        )
    pd.testing.assert_frame_equal(x["replicates"], y["replicates"])
    assert x["n_failed"] == y["n_failed"] > 0
    assert x["support_denominator"] == y["support_denominator"]
    with pytest.raises(ToytreeError):
        toytree.Alignment(data).select_sites(np.array([2**64 - 1], dtype=np.uint64))


@pytest.mark.parametrize("bound", [False, True])
@pytest.mark.parametrize("full", [False, True])
def test_simulation_default_alignment_and_explicit_dict(bound, full):
    """Formats change representation, never seeded bases or generating metadata."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    mixture = toytree.infer.SiteRateMixture([0, 2], [0.3, 0.7])
    method = (
        tree.pcm.simulate_sequence_alignment
        if bound
        else toytree.pcm.simulate_sequence_alignment
    )
    args = () if bound else (tree,)
    options = dict(nsites=100, seed=31, rate_mixture=mixture, full=full)
    default = method(*args, **options)
    explicit = method(*args, **options, return_type="alignment")
    legacy = method(*args, **options, return_type="dict")
    a = default["alignment"] if full else default
    b = explicit["alignment"] if full else explicit
    c = legacy["alignment"] if full else legacy
    assert isinstance(a, toytree.Alignment)
    assert a.to_dict() == b.to_dict() == c
    assert a.names == tuple(tree.get_tip_labels())
    if full:
        pd.testing.assert_frame_equal(
            default["ancestral_sequences"], legacy["ancestral_sequences"]
        )
        np.testing.assert_array_equal(
            default["site_categories"], legacy["site_categories"]
        )
        np.testing.assert_array_equal(default["site_rates"], legacy["site_rates"])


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
