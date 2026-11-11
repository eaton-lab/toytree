"""Render input validation, graphic publication, and documented workflows."""

import io
import json
import re
import shlex
import sys
from pathlib import Path

import pytest

import toytree
from toytree.cli import cli_figure
from toytree.cli.cli_figure import make_spec, read_spec, run_render, validate_spec
from toytree.cli.main import main, setup_parsers


@pytest.fixture
def spec():
    """Create a portable tree with one text layer for renderer tests."""
    result = make_spec(toytree.tree("((a:1,b:1)95:1,c:2);"), {})
    result["layers"] = [
        {"id": "labels", "method": "node-labels", "arguments": {"labels": "idx"}},
    ]
    return result


@pytest.fixture
def spec_path(tmp_path, spec):
    """Store a UTF-8 figure specification."""
    path = tmp_path / "figure.json"
    path.write_text(json.dumps(spec), encoding="utf-8")
    return path


def render_args(*args):
    """Build arguments through the public parser."""
    return setup_parsers().parse_args(["render", *map(str, args)])


@pytest.mark.parametrize(
    "text, message",
    [
        ("", "Empty figure specification"),
        (" \n\t", "Empty figure specification"),
        ("(a,b);", "draw --spec"),
        ('{"tree":', "line 1, column"),
        ('{"kind":1,"kind":2}', "duplicate"),
        ('{"tree":NaN}', "Nonfinite JSON"),
        ('{"tree":Infinity}', "Nonfinite JSON"),
        ("[]", "expected object"),
    ],
)
def test_read_spec_reports_bad_input(text, message, monkeypatch):
    """Report input problems without treating input as a tree or publishing bytes."""
    monkeypatch.setattr(sys, "stdin", io.StringIO(text))
    with pytest.raises(ValueError, match=message):
        read_spec("-")


def test_read_spec_rejects_terminal_without_waiting(monkeypatch):
    """Missing input should give guidance immediately instead of hanging."""

    class Terminal:
        def isatty(self):
            return True

        def read(self):
            pytest.fail("must not block on a terminal")

    monkeypatch.setattr(sys, "stdin", Terminal())
    with pytest.raises(ValueError, match="pipe draw --spec"):
        read_spec(None)


def test_read_spec_utf8_errors_and_missing_path(tmp_path):
    """Read files explicitly as UTF-8 and identify inaccessible sources."""
    path = tmp_path / "bad.json"
    path.write_bytes(b"\xff")
    with pytest.raises(ValueError, match="Cannot read figure specification"):
        read_spec(path)
    with pytest.raises(ValueError, match="Cannot read figure specification"):
        read_spec(tmp_path / "missing.json")


@pytest.mark.parametrize(
    "tree",
    [
        "/tmp/tree.nwk",
        "https://example.org/tree.nwk",
        "(a,b);(c,d);",
        "#NEXUS\nbegin trees; tree t=(a,b); end;",
    ],
)
def test_spec_requires_one_embedded_newick(spec, tree):
    """Figure trees must not invoke path/URL loading or silently discard trees."""
    spec["tree"] = tree
    with pytest.raises(ValueError, match="embedded Newick"):
        validate_spec(spec)


@pytest.mark.parametrize("newick", ["'a;b';", "('a;b':1,c:2);", "a;"])
def test_inline_parser_handles_single_tip_and_quoted_semicolons(
    spec, newick, monkeypatch
):
    """Parse embedded trees directly while retaining supported Newick labels."""
    spec["tree"] = newick

    def unexpected(*args, **kwargs):
        pytest.fail("must not invoke generic path/URL loader")

    monkeypatch.setattr(toytree, "tree", unexpected)
    canvas, _, mark, _ = cli_figure.execute_spec(spec)
    assert canvas is not None
    assert len(mark.ntable) >= 1


@pytest.mark.parametrize(
    "mapping",
    [
        {"feature": "dist", "format": "{}", "cmap": "BlueRed"},
        {"feature": "dist", "range": [1, 2], "cmap": "BlueRed"},
        {"feature": "", "format": "{}"},
    ],
)
def test_ambiguous_feature_descriptors_are_rejected(spec, mapping):
    """The adapter must not silently discard competing mapping instructions."""
    spec["draw"]["node_colors"] = mapping
    with pytest.raises(ValueError):
        validate_spec(spec)


@pytest.mark.parametrize(
    "options",
    [
        ["--open", "-o", "-"],
        ["-o", ""],
    ],
)
def test_invalid_modes_fail_before_input(options, monkeypatch):
    """Detect conflicting output intent before waiting for stdin."""

    def unexpected(*args):
        pytest.fail("must not read input")

    monkeypatch.setattr(cli_figure, "read_spec", unexpected)
    with pytest.raises(ValueError):
        run_render(render_args(*options))


@pytest.mark.parametrize("options", [["--validate"], ["--schema", "--validate"]])
def test_removed_validate_flag_is_rejected(options, capsys):
    """The removed flag is rejected rather than silently bypassing export."""
    with pytest.raises(SystemExit) as error:
        render_args(*options)
    assert error.value.code == 2
    assert "unrecognized arguments: --validate" in capsys.readouterr().err


def test_render_checks_deferred_svg_errors_before_publication(
    spec_path, monkeypatch, capsys
):
    """Normal rendering catches deferred errors before replacing a graphic."""
    import toyplot.svg

    target = spec_path.parent / "figure.svg"
    args = render_args("-i", spec_path, "-o", target)
    assert run_render(args) == 0
    original = target.read_bytes()
    assert original.startswith(b"<svg")
    before = set(spec_path.parent.iterdir())
    assert capsys.readouterr().out == ""

    def fail(*args):
        raise ValueError("deferred renderer failure")

    monkeypatch.setattr(toyplot.svg, "render", fail)
    with pytest.raises(ValueError, match="deferred renderer failure"):
        run_render(args)
    assert target.read_bytes() == original
    assert set(spec_path.parent.iterdir()) == before
    with pytest.raises(ValueError, match="deferred renderer failure"):
        run_render(render_args("-i", spec_path, "-f", "svg"))
    assert capsys.readouterr().out == ""


def test_selection_errors_identify_layer(spec_path, spec):
    """Layer identity remains available when selection fails before mark creation."""
    spec["layers"][0]["arguments"]["selection"] = {"nodes": ["absent-node"]}
    spec_path.write_text(json.dumps(spec))
    with pytest.raises(ValueError, match=r"Layer labels \(node-labels\)"):
        run_render(render_args("-i", spec_path, "-f", "svg"))


@pytest.mark.parametrize(
    "fmt, header",
    [
        ("svg", b"<svg"),
        ("pdf", b"%PDF"),
        ("png", b"\x89PNG"),
        ("html", b'<div class="toyplot"'),
    ],
)
def test_render_all_formats_and_suffix_override(spec_path, fmt, header):
    """Render real bytes using each backend and the resolved filename."""
    output = spec_path.parent / "result.other"
    assert (
        run_render(render_args("-i", spec_path, "-o", output, "-f", fmt.upper())) == 0
    )
    assert not output.exists()
    assert header in output.with_suffix("." + fmt).read_bytes()[:200]


@pytest.mark.parametrize("output", [[], ["-o", "-"]])
def test_render_graphic_stdout(spec_path, output, monkeypatch):
    """Both stdout spellings contain graphic bytes and no diagnostics."""
    with io.TextIOWrapper(io.BytesIO()) as stream:
        with monkeypatch.context() as patch:
            patch.setattr(sys, "stdout", stream)
            run_render(render_args("-i", spec_path, "-f", "svg", *output))
            stream.flush()
            assert stream.buffer.getvalue().startswith(b"<svg")


def test_render_default_pdf_to_stdout(spec_path, monkeypatch):
    """The fallback format remains PDF when no suffix or -f is available."""
    with io.TextIOWrapper(io.BytesIO()) as stream:
        with monkeypatch.context() as patch:
            patch.setattr(sys, "stdout", stream)
            run_render(render_args("-i", spec_path))
            stream.flush()
            assert stream.buffer.getvalue().startswith(b"%PDF")


@pytest.mark.parametrize("mode", ["same", "hardlink", "symlink"])
def test_render_preserves_input_spec_after_suffix_resolution(
    spec_path, mode, monkeypatch
):
    """Suffix overrides and alternate path names cannot replace input JSON."""
    source = spec_path.with_suffix(".svg")
    spec_path.rename(source)
    target = source.parent / "alias.svg"
    if mode == "same":
        target = source
    elif mode == "hardlink":
        target.hardlink_to(source)
    else:
        target.symlink_to(source)
    before = source.read_bytes()

    def unexpected(*args):
        pytest.fail("collision must be detected before reading or rendering")

    monkeypatch.setattr(cli_figure, "read_spec", unexpected)
    with pytest.raises(ValueError, match="overwrite the input specification"):
        run_render(
            render_args("-i", source, "-o", target.with_suffix(".pdf"), "-f", "svg")
        )
    assert source.read_bytes() == before


def test_invalid_output_directory_fails_before_reading(tmp_path, monkeypatch):
    """Do not consume a piped specification for a nonexistent output directory."""

    def unexpected(*args):
        pytest.fail("must not read input")

    monkeypatch.setattr(cli_figure, "read_spec", unexpected)
    for path in (tmp_path, tmp_path / "absent" / "figure.svg"):
        with pytest.raises(ValueError, match="directory"):
            run_render(render_args("-o", path))


def test_export_failure_preserves_destination_and_stdout(
    spec_path, monkeypatch, capsys
):
    """Partial backend output stays in staging and never replaces the destination."""
    target = spec_path.parent / "figure.svg"
    target.write_bytes(b"original")

    def fail(canvas, path):
        Path(path).write_bytes(b"partial")
        raise ValueError("export failure")

    monkeypatch.setattr(toytree, "save", fail)
    with pytest.raises(ValueError, match="export failure"):
        run_render(render_args("-i", spec_path, "-o", target))
    assert target.read_bytes() == b"original"
    with pytest.raises(ValueError, match="export failure"):
        run_render(render_args("-i", spec_path, "-f", "svg"))
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("phase", ["write", "replace"])
def test_atomic_publication_cleans_staging_files(tmp_path, monkeypatch, phase):
    """Even partial staging writes and failed replacement leave no extra files."""
    target = tmp_path / "out.svg"
    target.write_bytes(b"original")
    from toytree.cli import _publication

    original = _publication.tempfile.NamedTemporaryFile

    class FailedWriter:
        def __init__(self, **kwargs):
            self.file = original(**kwargs)
            self.name = self.file.name

        def __enter__(self):
            return self

        def __exit__(self, *args):
            self.file.close()

        def write(self, payload):
            self.file.write(b"partial")
            raise OSError("write failed")

    def fail(*args):
        raise OSError("replace failed")

    if phase == "write":
        monkeypatch.setattr(_publication.tempfile, "NamedTemporaryFile", FailedWriter)
    else:
        monkeypatch.setattr(_publication.os, "replace", fail)
    with pytest.raises(OSError):
        _publication.publish(b"new", target)
    assert target.read_bytes() == b"original"
    assert list(tmp_path.iterdir()) == [target]


@pytest.mark.parametrize("raises", [False, True])
def test_open_failure_reports_retained_graphic(spec_path, monkeypatch, raises):
    """The user can recover a saved file even when its application cannot open."""
    opened = []

    def opener(path):
        opened.append(Path(path))
        if raises:
            raise OSError("opener failed")
        return False

    monkeypatch.setattr("toytree.cli.cli_draw.open_with_default_viewer", opener)
    try:
        with pytest.raises(OSError, match="Saved .*but could not open") as error:
            run_render(render_args("-i", spec_path, "-f", "svg", "--open"))
        assert str(opened[0]) in str(error.value)
        assert opened[0].read_bytes().startswith(b"<svg")
    finally:
        for path in opened:
            path.unlink(missing_ok=True)


def test_gio_viewer_uses_open_subcommand(monkeypatch, tmp_path):
    """The Linux fallback needs `gio open FILE`, not `gio FILE`."""
    from toytree.cli.cli_draw import open_with_default_viewer

    calls = []
    monkeypatch.setattr("platform.system", lambda: "Linux")
    monkeypatch.setattr(
        "shutil.which", lambda name: "/usr/bin/gio" if name == "gio" else None
    )
    monkeypatch.setattr("subprocess.Popen", lambda args: calls.append(args))
    path = tmp_path / "figure space.svg"
    assert open_with_default_viewer(str(path)) is True
    assert calls == [["/usr/bin/gio", "open", str(path)]]


def test_render_help_and_examples(tmp_path, monkeypatch, capsys):
    """All help workflows run, including generated input and annotation pipelines."""
    monkeypatch.chdir(tmp_path)
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    tree.write("TRE.nwk", include_metadata=True)
    with pytest.raises(SystemExit):
        setup_parsers().parse_args(["render", "-h"])
    help_text = capsys.readouterr().out
    for heading in (
        "Input:",
        "Output:",
        "Options:",
        "Examples\n--------",
    ):
        assert heading in help_text
    assert "--validate" not in help_text
    positions = []
    for line in help_text.split("Examples\n", 1)[0].splitlines():
        if line.startswith("  -"):
            positions.append(re.search(r"\S  +(\S)", line).start(1))
            assert len(line) <= 120
    assert len(set(positions)) == 1
    opened = []
    monkeypatch.setattr(
        "toytree.cli.cli_draw.open_with_default_viewer",
        lambda path: opened.append(path) or True,
    )
    for line in help_text.splitlines():
        if not line.startswith("$ "):
            continue
        payload = b""
        for stage in line[2:].split(" | "):
            tokens = shlex.split(stage)
            output = None
            if ">" in tokens:
                index = tokens.index(">")
                output = Path(tokens[index + 1])
                tokens = tokens[:index]
            with io.TextIOWrapper(io.BytesIO(payload)) as source:
                with io.TextIOWrapper(io.BytesIO()) as sink:
                    with monkeypatch.context() as patch:
                        patch.setattr(sys, "stdin", source)
                        patch.setattr(sys, "stdout", sink)
                        assert main(shlex.join(tokens[1:])) == 0
                        sink.flush()
                        payload = sink.buffer.getvalue()
            if output:
                output.write_bytes(payload)
    assert json.loads(Path("figure.json").read_text())["kind"] == "toytree.figure"
    assert Path("figure.pdf").read_bytes().startswith(b"%PDF")
    assert Path("figure.svg").read_bytes().startswith(b"<svg")
    assert Path("annotated.svg").read_bytes().startswith(b"<svg")
    assert opened == ["figure.html"]


def test_bad_background_fails_cleanly_without_publication(spec_path, spec, capsys):
    """Invalid CSS colors must not silently become an unstyled canvas."""
    spec["background"] = "not-a-color"
    spec_path.write_text(json.dumps(spec))
    assert main(shlex.join(["render", "-i", str(spec_path), "-f", "svg"])) == 1
    output = capsys.readouterr()
    assert output.out == ""
    assert "spec.background" in output.err
    assert "Traceback" not in output.err


def test_open_without_output_retains_complete_temporary_pdf(spec_path, monkeypatch):
    """The default viewer receives a retained complete file, not export staging."""
    opened = []
    monkeypatch.setattr(
        "toytree.cli.cli_draw.open_with_default_viewer",
        lambda path: opened.append(Path(path)) or True,
    )
    try:
        assert run_render(render_args("-i", spec_path, "--open")) == 0
        assert len(opened) == 1
        assert opened[0].suffix == ".pdf"
        assert opened[0].read_bytes().startswith(b"%PDF")
    finally:
        for path in opened:
            path.unlink(missing_ok=True)


def test_failed_retained_temp_publication_removes_placeholder(spec_path, monkeypatch):
    """A failed save for --open leaves neither an empty file nor an application call."""
    targets = []

    def fail(payload, path):
        targets.append(path)
        raise OSError("publication failed")

    def unexpected(path):
        pytest.fail("must not open an incomplete graphic")

    monkeypatch.setattr(cli_figure, "publish", fail)
    monkeypatch.setattr("toytree.cli.cli_draw.open_with_default_viewer", unexpected)
    with pytest.raises(OSError, match="publication failed"):
        run_render(render_args("-i", spec_path, "--open", "-f", "svg"))
    assert len(targets) == 1
    assert not targets[0].exists()
