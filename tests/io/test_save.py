#!/usr/bin/env python

"""Tests for `toytree.io.src.save`."""

from __future__ import annotations

import xml.etree.ElementTree as xml
from collections.abc import Callable
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

import toytree
from toytree.io.src.save import (
    _canvas_has_toytree_linear_gradients,
    _get_reportlab_unsupported_svg_features,
    save,
)


def _make_svg_root(*, path_fill: bool = False, gradient: bool = False) -> xml.Element:
    """Return a minimal SVG root for renderer-selection tests."""
    root = xml.fromstring(
        "<svg width='10px' height='10px' "
        "style='background-color:transparent;border-style:none;border-width:0'/>"
    )
    if gradient:
        defs = xml.SubElement(root, "defs")
        xml.SubElement(defs, "linearGradient", id="grad")
    if path_fill:
        xml.SubElement(
            root,
            "path",
            d="M 0 0 L 1 0 L 0 1 Z",
            style="fill:rgb(255,0,0);fill-opacity:1",
        )
    return root


def test_detector_false_on_plain_canvas(
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Detector returns False for canvases without gradient edge marks."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    assert not _canvas_has_toytree_linear_gradients(canvas)


def test_detector_true_on_gradient_edge_canvas(
    gradient_canvas_factory: Callable[[], object],
) -> None:
    """Detector returns True when a gradient edge mark is present."""
    canvas = gradient_canvas_factory()
    assert _canvas_has_toytree_linear_gradients(canvas)


@pytest.mark.parametrize("suffix", [".html", ".svg"])
def test_vector_gradient_opacity_without_cairo(tmp_path, suffix):
    """Preserve stop alpha and fill opacity in the actual saved vector markup."""
    tree = toytree.tree("(a:1,b:1);")
    canvas, axes, _ = tree.draw()
    tree.annotate.add_edges(
        axes,
        color=[(0, 0, 1, 0.75), (0, 0, 1, 1), (1, 0, 0, 0.25)],
        use_color_gradient=True,
    )
    tree.annotate.add_color_scale(axes, 0, 1, style={"fill_opacity": 0.5})
    path = tmp_path / f"paint{suffix}"
    save(canvas, path)
    root = xml.parse(path)
    edge = root.find(".//*[@id='GradientLine-0']")
    ref = edge.get("stroke").removeprefix("url(#").removesuffix(")")
    gradient = root.find(f".//{{*}}linearGradient[@id='{ref}']")
    assert [float(stop.get("stop-opacity", 1)) for stop in gradient] == [0.25, 0.75]
    scale = root.find(".//*[@class='toytree-Annotation-ColorScale']/{*}rect")
    assert "fill:url(#" in scale.get("style")
    assert "fill-opacity:0.5" in scale.get("style").split(";")


@patch("toyplot.svg.render")
def test_save_svg_allows_gradient_canvas(
    mock_render,
    gradient_canvas_factory: Callable[[], object],
) -> None:
    """SVG export remains allowed for canvases with gradients."""
    canvas = gradient_canvas_factory()
    save(canvas, "tmp-output.svg")
    mock_render.assert_called_once()


@patch("toyplot.html.render")
def test_save_html_allows_gradient_canvas(
    mock_render,
    gradient_canvas_factory: Callable[[], object],
) -> None:
    """HTML export remains allowed for canvases with gradients."""
    canvas = gradient_canvas_factory()
    save(canvas, "tmp-output.html")
    mock_render.assert_called_once()


def test_save_pdf_auto_uses_cairosvg_and_passes_options(
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Auto backend prefers CairoSVG for PDF export when available."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    mock_cairo = SimpleNamespace(svg2pdf=Mock(), svg2png=Mock())

    with (
        patch("toytree.io.src.save._import_cairosvg", return_value=mock_cairo),
        patch("toytree.io.src.save._render_svg_root", return_value=_make_svg_root()),
    ):
        save(
            canvas,
            "tmp-output.PDF",
            dpi=300,
            scale=2.0,
            background_color="white",
            output_width=1200,
            output_height=800,
        )

    mock_cairo.svg2pdf.assert_called_once()
    kwargs = mock_cairo.svg2pdf.call_args.kwargs
    assert kwargs["write_to"] == "tmp-output.PDF"
    assert kwargs["dpi"] == 300
    assert kwargs["scale"] == 2.0
    assert kwargs["background_color"] == "white"
    assert kwargs["output_width"] == 1200
    assert kwargs["output_height"] == 800
    assert kwargs["bytestring"].startswith(b"<svg")


def test_save_png_explicit_cairosvg_missing_raises(
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Explicit CairoSVG backend raises clearly if CairoSVG is unavailable."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    with patch("toytree.io.src.save._import_cairosvg", return_value=None):
        with pytest.raises(ImportError, match="backend='cairosvg'"):
            save(canvas, "tmp-output.png", backend="cairosvg")


@pytest.mark.parametrize("suffix", [".png", ".pdf"])
@pytest.mark.parametrize("error", [ImportError("No CairoSVG"), OSError("No Cairo DLL")])
def test_auto_falls_back_when_cairosvg_cannot_load(suffix, error, tmp_path, capsys):
    """Missing Python or native dependencies follow the same fallback policy."""
    canvas, _, _ = toytree.tree("(a:1,b:1);").draw()
    output = tmp_path / f"tree{suffix}"
    with (
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(import_module=Mock(side_effect=error)),
        ),
        patch("toytree.io.src.save._get_renderer_for_suffix") as get_renderer,
    ):
        save(canvas, output)
    get_renderer.return_value.assert_called_once_with(canvas, str(output))
    warning = capsys.readouterr().err
    assert "falling back to legacy reportlab" in warning
    assert "native Cairo" in warning
    assert "pip install 'toytree[export]'" in warning
    assert "conda install -c conda-forge cairosvg cairo" in warning


@pytest.mark.parametrize("suffix", [".png", ".pdf"])
def test_explicit_cairosvg_reports_native_load_failure(suffix, tmp_path):
    """An explicit backend reports installation help and preserves the cause."""
    canvas, _, _ = toytree.tree("(a:1,b:1);").draw()
    error = OSError("cannot load library libcairo.so.2")
    output = tmp_path / f"tree{suffix}"
    with (
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(import_module=Mock(side_effect=error)),
        ),
        patch("toytree.io.src.save._get_renderer_for_suffix") as get_renderer,
        pytest.raises(ImportError, match="native Cairo") as caught,
    ):
        save(canvas, output, backend="cairosvg")
    assert caught.value.__cause__ is error
    assert "pip install 'toytree[export]'" in str(caught.value)
    assert "conda install -c conda-forge cairosvg cairo" in str(caught.value)
    get_renderer.assert_not_called()
    assert not output.exists()


@pytest.mark.parametrize(
    "suffix,backend",
    [(".html", "auto"), (".svg", "auto"), (".pdf", "reportlab"), (".png", "reportlab")],
)
def test_other_export_paths_do_not_load_cairosvg(suffix, backend, tmp_path):
    """A broken optional Cairo installation does not affect other backends."""
    canvas, _, _ = toytree.tree("(a:1,b:1);").draw()
    output = tmp_path / f"tree{suffix}"
    with (
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(import_module=Mock(side_effect=OSError("No Cairo DLL"))),
        ) as load,
        patch("toytree.io.src.save._get_renderer_for_suffix") as get_renderer,
    ):
        save(canvas, output, backend=backend)
    load.import_module.assert_not_called()
    get_renderer.return_value.assert_called_once_with(canvas, str(output))


@pytest.mark.parametrize("suffix", [".png", ".pdf"])
@pytest.mark.parametrize("backend", ["auto", "cairosvg"])
def test_cairosvg_output_errors_are_not_treated_as_missing_library(
    suffix,
    backend,
    tmp_path,
    capsys,
):
    """Once CairoSVG loads, output errors propagate without a fallback attempt."""
    canvas, _, _ = toytree.tree("(a:1,b:1);").draw()
    error = PermissionError("output is not writable")
    cairo = SimpleNamespace(
        svg2png=Mock(side_effect=error),
        svg2pdf=Mock(side_effect=error),
    )
    with (
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(import_module=Mock(return_value=cairo)),
        ),
        patch("toytree.io.src.save._get_renderer_for_suffix") as get_renderer,
        pytest.raises(PermissionError) as caught,
    ):
        save(canvas, tmp_path / f"tree{suffix}", backend=backend)
    assert caught.value is error
    get_renderer.assert_not_called()
    assert not capsys.readouterr().err


def test_unexpected_cairosvg_import_error_propagates(tmp_path):
    """Programming errors in an installed backend are not hidden by fallback."""
    canvas, _, _ = toytree.tree("(a:1,b:1);").draw()
    with (
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(
                import_module=Mock(
                    side_effect=RuntimeError("unexpected initialization failure"),
                ),
            ),
        ),
        pytest.raises(RuntimeError, match="unexpected initialization"),
    ):
        save(canvas, tmp_path / "tree.pdf")


@patch("toyplot.pdf.render")
def test_save_pdf_auto_falls_back_to_reportlab_and_warns(
    mock_render,
    gradient_canvas_factory: Callable[[], object],
    capsys,
) -> None:
    """Auto PDF export falls back to ReportLab with a clear warning."""
    canvas = gradient_canvas_factory()
    with patch("toytree.io.src.save._import_cairosvg", return_value=None):
        save(canvas, "tmp-output.pdf")

    err = capsys.readouterr().err
    assert "falling back to legacy reportlab PDF export" in err
    assert "linear gradients" in err
    mock_render.assert_called_once_with(canvas, "tmp-output.pdf")


@patch("toyplot.pdf.render")
def test_save_pdf_reportlab_warns_on_filled_paths(
    mock_render,
    capsys,
) -> None:
    """Explicit ReportLab export warns when SVG contains filled paths."""
    tree = toytree.rtree.coalescent_tree(20, seed=123)
    trait = tree.pcm.simulate_discrete_trait(
        nstates=3,
        model="ER",
        seed=1234,
        tips_only=True,
        relative_rates=3 / tree.treenode.height,
    )
    fit = tree.pcm.infer_ancestral_states_discrete_ctmc(trait, nstates=3, model="ER")
    canvas, axes, _ = tree.draw(layout="d", scale_bar=True, width=700)
    tree.annotate.add_node_pie_markers(
        axes,
        fit["data"]["X_anc_posterior"],
        colors="Set2",
        istroke_width=1,
    )

    save(canvas, "tmp-output.pdf", backend="reportlab")

    err = capsys.readouterr().err
    assert "filled paths" in err
    assert "elliptical arcs" in err
    assert "SVG or HTML" in err
    assert "backend='cairosvg'" in err
    mock_render.assert_called_once_with(canvas, "tmp-output.pdf")


@patch("toyplot.svg.render")
def test_save_svg_temporary_background_override(
    mock_render,
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """SVG export can temporarily override canvas background color."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    canvas.style["background-color"] = "white"

    def _assert_black(arg_canvas, _path) -> None:
        assert arg_canvas.style["background-color"] == "black"

    mock_render.side_effect = _assert_black
    save(canvas, "tmp-output.svg", background_color="black")
    assert canvas.style["background-color"] == "white"
    mock_render.assert_called_once()


@patch("toyplot.pdf.render")
def test_save_pdf_reportlab_background_override_is_temporary(
    mock_render,
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Legacy ReportLab export restores background after render."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    canvas.style["background-color"] = "white"

    def _assert_blue(arg_canvas, _path) -> None:
        assert arg_canvas.style["background-color"] == "blue"

    mock_render.side_effect = _assert_blue
    save(canvas, "tmp-output.pdf", backend="reportlab", background_color="blue")
    assert canvas.style["background-color"] == "white"
    mock_render.assert_called_once()


def test_save_svg_rejects_non_auto_backend(
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Backend overrides are rejected for HTML and SVG outputs."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    with pytest.raises(ValueError, match="only applies to PDF and PNG"):
        save(canvas, "tmp-output.svg", backend="cairosvg")


def test_save_rejects_unknown_backend(
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Unknown export backend names raise a clear error."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    with pytest.raises(ValueError, match="Unknown backend"):
        save(canvas, "tmp-output.pdf", backend="bogus")


@patch("toyplot.html.render")
def test_save_without_suffix_defaults_to_html(
    mock_render,
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Missing filename suffix defaults to .html output."""
    tree = make_unittree(6, seed=123)
    canvas, _, _ = tree.draw()
    save(canvas, "tmp-output")
    mock_render.assert_called_once_with(canvas, "tmp-output.html")


def test_save_raises_type_error_on_non_canvas_input() -> None:
    """Invalid canvas-like inputs raise a clear TypeError."""
    with pytest.raises(TypeError, match="Canvas-like object"):
        save(canvas={}, path="tmp-output.svg")


@pytest.mark.parametrize("command", ["A", "a"])
@pytest.mark.parametrize("suffix", [".png", ".pdf"])
@pytest.mark.parametrize("backend", ["auto", "reportlab"])
def test_save_warns_on_unfilled_arcs(command, suffix, backend, capsys) -> None:
    """Arc strokes require a warning even when there are no filled paths."""
    canvas, _, _ = toytree.rtree.unittree(4, seed=1).draw()
    root = _make_svg_root()
    xml.SubElement(
        root,
        "path",
        d=f"M0,0{command}5,5,0,0,1,10,0",
        style="fill:none;stroke:black",
    )
    renderer = Mock()
    with (
        patch("toytree.io.src.save._import_cairosvg", return_value=None),
        patch("toytree.io.src.save._render_svg_root", return_value=root),
        patch("toytree.io.src.save._get_renderer_for_suffix", return_value=renderer),
    ):
        save(canvas, f"arcs{suffix}", backend=backend)
    err = capsys.readouterr().err
    assert "elliptical arcs" in err
    assert "filled paths" not in err
    assert "SVG or HTML" in err
    assert "cairosvg" in err
    renderer.assert_called_once_with(canvas, f"arcs{suffix}")


def test_reportlab_detection_collects_arcs_after_filled_paths() -> None:
    """An earlier filled path must not hide arcs on subsequent SVG elements."""
    root = xml.fromstring(
        '<svg xmlns="http://www.w3.org/2000/svg">'
        '<defs><linearGradient id="gradient"/></defs>'
        '<g style="fill:red"><path d="M0 0L1 0L1 1Z"/></g>'
        '<path d="M0 0A1 1 0 0 1 2 0" fill="none"/>'
        '<path d="M0 0a1 1 0 0 1 2 0" fill="none"/>'
        "</svg>"
    )
    assert _get_reportlab_unsupported_svg_features(root) == [
        "linear gradients",
        "filled paths",
        "elliptical arcs",
    ]


def test_reportlab_detection_ignores_supported_line_and_cubic_paths() -> None:
    """Names, colors, and exponent notation must not be mistaken for arc commands."""
    root = _make_svg_root()
    xml.SubElement(
        root,
        "path",
        id="Arc",
        d="M1e-3 0L1 1C2 2 3 3 4 4Z",
        style="fill:none;stroke:salmon",
    )
    assert _get_reportlab_unsupported_svg_features(root) == []


@pytest.mark.parametrize("suffix", [".png", ".pdf"])
def test_auto_cairosvg_preserves_arc_svg_and_does_not_warn(suffix, capsys) -> None:
    """Available CairoSVG receives intact arcs without invoking ReportLab."""
    canvas, _, _ = toytree.rtree.unittree(4, seed=1).draw()
    root = _make_svg_root(path_fill=True)
    xml.SubElement(root, "path", d="M0 0A1 1 0 0 1 2 0", fill="none")
    cairo = SimpleNamespace(svg2png=Mock(), svg2pdf=Mock())
    with (
        patch("toytree.io.src.save._import_cairosvg", return_value=cairo),
        patch("toytree.io.src.save._render_svg_root", return_value=root),
        patch("toytree.io.src.save._get_renderer_for_suffix") as legacy,
    ):
        save(canvas, f"arcs{suffix}")
    selected = cairo.svg2png if suffix == ".png" else cairo.svg2pdf
    selected.assert_called_once()
    assert b"M0 0A1 1 0 0 1 2 0" in selected.call_args.kwargs["bytestring"]
    legacy.assert_not_called()
    assert not capsys.readouterr().err
