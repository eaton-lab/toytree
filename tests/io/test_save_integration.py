#!/usr/bin/env python

"""Integration tests for CairoSVG-backed save() export."""

from __future__ import annotations

import re
import shutil
import subprocess
import xml.etree.ElementTree as xml
from collections.abc import Callable
from io import BytesIO
from pathlib import Path

import numpy as np
import pytest
import toyplot.color
import toyplot.svg

import toytree

cairosvg = pytest.importorskip("cairosvg")
Image = pytest.importorskip("PIL.Image")

pytestmark = pytest.mark.integration


def _png_stats(path: Path) -> dict[str, object]:
    """Return simple image stats for an exported PNG."""
    with Image.open(path) as image:
        rgba = np.asarray(image.convert("RGBA"))
    opaque = rgba[rgba[..., 3] > 0]
    unique_colors = 0
    if opaque.size:
        unique_colors = np.unique(opaque.reshape(-1, 4), axis=0).shape[0]
    return {
        "shape": rgba.shape,
        "alpha_max": int(rgba[..., 3].max()),
        "alpha_min": int(rgba[..., 3].min()),
        "unique_colors": int(unique_colors),
        "corner": tuple(int(i) for i in rgba[0, 0]),
    }


def _assert_pdf_written(path: Path) -> None:
    """Assert that a non-empty PDF file was written."""
    data = path.read_bytes()
    assert data.startswith(b"%PDF")
    assert len(data) > 1500


def _rasterize_pdf(path: Path) -> Path:
    """Render at the CSS pixel density used by CairoSVG."""
    pdftoppm = shutil.which("pdftoppm")
    if pdftoppm is None:
        pytest.skip("PDF pixel checks require Poppler pdftoppm")
    stem = path.with_name("pdf-raster")
    subprocess.run(
        [pdftoppm, "-png", "-r", "96", "-singlefile", str(path), str(stem)],
        check=True,
        capture_output=True,
    )
    return stem.with_suffix(".png")


def test_export_diagnostics_check_actual_glyph_coverage():
    """A valid PNG and PDF can still contain a missing-glyph box."""
    report = toytree.io.check_export_dependencies()
    assert report["ok"], report
    assert report["cairo"] and report["cairosvg"]
    assert report["missing_glyphs"] == []
    # Unicode reserves this noncharacter permanently.
    report = toytree.io.check_export_dependencies(text="Taxon_1\U0010ffff")
    assert report["png"] and report["pdf"]
    assert report["missing_glyphs"] == ["\U0010ffff"]
    assert not report["ok"]


@pytest.mark.parametrize("format_name", ["png", "pdf"])
def test_export_diagnostics_isolate_conversion_errors(monkeypatch, format_name):
    """A failed conversion should leave the other format's result available."""
    import cairosvg

    def fail(**kwargs):
        raise OSError("conversion failed")

    monkeypatch.setattr(cairosvg, f"svg2{format_name}", fail)
    report = toytree.io.check_export_dependencies(text="Taxon_1")
    assert not report["ok"]
    assert report[format_name] is False
    other = "pdf" if format_name == "png" else "png"
    assert report[other] is True
    assert any("conversion failed" in message for message in report["errors"])


@pytest.mark.parametrize("suffix", [".png", ".pdf"])
def test_tip_letters_have_distinct_shapes(tmp_path, suffix):
    """An x has ink at its center and an o has a hole, unlike two boxes."""
    tree = toytree.tree("(o:1,x:1);")
    canvas, _, _ = tree.draw(
        width=360, height=240, tip_labels_style={"font-size": 32, "fill": "red"}
    )
    output = tmp_path / f"letters{suffix}"
    toytree.save(canvas, output, background_color="white")
    if suffix == ".pdf":
        output = _rasterize_pdf(output)
    with Image.open(output) as image:
        pixels = np.asarray(image.convert("RGB"))
    # Use the ink bounds of each red tip label, independent of the selected
    # font's exact position, size, antialiasing, and the black tree branches.
    red = (pixels[..., 0] > 180) & (pixels[..., 1] < 150)
    for letter, region in zip(("x", "o"), np.vsplit(red, 2)):
        y, x = np.nonzero(region)
        assert x.size, f"Missing {letter} in {suffix}"
        glyph = region[y.min() : y.max() + 1, x.min() : x.max() + 1]
        h, w = glyph.shape
        middle = glyph[h * 2 // 5 : h * 3 // 5 + 1, w * 2 // 5 : w * 3 // 5 + 1]
        assert bool(middle.any()) == (letter == "x"), (letter, suffix)


def test_pdf_preserves_tip_label_text(tmp_path):
    """Require recoverable names as well as recognizable individual glyphs."""
    pdftotext = shutil.which("pdftotext")
    if not pdftotext:
        pytest.skip("PDF text checks require Poppler pdftotext")
    tree = toytree.tree("((Alpha:1,Beta:1):1,Gamma:2,Delta:2);")
    canvas, _, _ = tree.draw(width=520, height=300)
    output = tmp_path / "names.pdf"
    toytree.save(canvas, output, backend="cairosvg")
    labels = subprocess.check_output([pdftotext, str(output), "-"], text=True)
    assert sorted(labels.split()) == sorted(tree.get_tip_labels())


def test_save_png_respects_output_width_and_background_override(
    tmp_path: Path,
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """PNG export respects explicit output width and background override."""
    tree = make_unittree(8, seed=123)
    canvas, _, _ = tree.draw(width=300, height=300)

    transparent_path = tmp_path / "transparent.png"
    white_path = tmp_path / "white.png"

    toytree.save(
        canvas,
        transparent_path,
        backend="cairosvg",
        output_width=900,
        background_color="transparent",
    )
    toytree.save(
        canvas,
        white_path,
        backend="cairosvg",
        output_width=900,
        background_color="white",
    )

    transparent = _png_stats(transparent_path)
    white = _png_stats(white_path)
    assert transparent["shape"][1] == 900
    assert white["shape"][1] == 900
    assert transparent["corner"][3] == 0
    assert white["corner"][:3] == (255, 255, 255)
    assert white["corner"][3] == 255


@pytest.mark.parametrize("backend", ["auto", "cairosvg"])
@pytest.mark.parametrize("suffix", [".png", ".pdf"])
def test_save_pie_wedges_preserve_each_state_color(
    tmp_path: Path,
    backend: str,
    suffix: str,
    capsys,
) -> None:
    """Mixed wedges, not just solid controls, survive CairoSVG PNG and PDF export."""
    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    probabilities = np.array(
        [
            [1.0, 0.0, 0.0],  # Solid controls alone cannot detect dropped paths.
            [0.0, 1.0, 0.0],
            [0.7, 0.3, 0.0],  # Large arc and a zero-probability state.
            [0.2, 0.3, 0.5],
            [0.2, 0.3, 0.5],
            [0.2, 0.3, 0.5],
            [0.2, 0.3, 0.5],
        ]
    )
    canvas, axes, _ = tree.draw(width=400, height=360, tip_labels=False)
    tree.annotate.add_node_pie_markers(
        axes,
        probabilities,
        mask=False,
        size=18,
        colors=[toytree.color.ToyColor(value) for value in ["red", "lime", "blue"]],
    )
    root = toyplot.svg.render(canvas)
    centers = {}
    for element in root.iter():
        pie_id = element.get("id", "")
        if re.fullmatch(r"pie-\d+", pie_id):
            match = re.search(
                r"translate\(([^,]+),([^\)]+)\)", element.get("transform")
            )
            centers[int(pie_id.split("-")[1])] = tuple(float(i) for i in match.groups())
    assert len(centers) == len(probabilities)

    output = tmp_path / f"pies{suffix}"
    toytree.save(canvas, output, backend=backend, background_color="white")
    assert not capsys.readouterr().err
    if suffix == ".pdf":
        _assert_pdf_written(output)
        output = _rasterize_pdf(output)
    with Image.open(output) as image:
        pixels = np.asarray(image.convert("RGB"))
    assert pixels.shape[:2] == (360, 400)
    for index, (xpos, ypos) in centers.items():
        x, y = round(xpos), round(ypos)
        interior = pixels[y - 10 : y + 11, x - 10 : x + 11]
        for channel, probability in enumerate(probabilities[index]):
            colored = (interior[..., channel] > 200) & np.all(
                np.delete(interior, channel, axis=2) < 50,
                axis=2,
            )
            if probability:
                assert colored.sum() > 12, (suffix, backend, index, channel)
            else:
                assert colored.sum() == 0, (suffix, backend, index, channel)


def _export_pixels(path):
    """Inspect the saved file, including the SVG embedded in an HTML figure."""
    if path.suffix == ".pdf":
        path = _rasterize_pdf(path)
    elif path.suffix in (".html", ".svg"):
        svg = next(xml.parse(path).getroot().iter("{http://www.w3.org/2000/svg}svg"))
        path = BytesIO(cairosvg.svg2png(bytestring=xml.tostring(svg)))
    with Image.open(path) as image:
        return np.asarray(image.convert("RGBA"), dtype=float) / 255


@pytest.mark.parametrize("suffix", [".html", ".svg", ".png", ".pdf"])
@pytest.mark.parametrize("opacity", [0.5, [0.5, 0.25, 0]], ids=["group", "per-edge"])
def test_export_gradient_and_fill_opacity(tmp_path, suffix, opacity):
    """Check actual color and coverage of strokes, gradient fills, and solid fills."""
    tree = toytree.tree("(a:1,b:1,c:1);")
    canvas, axes, _ = tree.draw(
        width=560, height=420, edge_type="c", edge_widths=0, tip_labels=False
    )
    red, blue = (1, 0, 0, 0.25), (0, 0, 1, 0.75)
    tree.annotate.add_edges(
        axes,
        color=[blue, blue, blue, red],
        width=20,
        opacity=opacity,
        use_color_gradient=True,
    )
    tree.annotate.add_tip_tiles(
        axes, color=["lime", "red", "blue"], opacity=[0.5, 0, 1], depth=40, offset=14
    )
    tree.annotate.add_color_scale(
        axes,
        0,
        1,
        colormap=toyplot.color.LinearMap(toyplot.color.Palette([red, blue])),
        side="bottom",
        position=(-0.5, -1),
        ticks=[],
        length=280,
        thickness=28,
        style={"fill-opacity": 0.5, "stroke": "lime", "stroke-width": 6},
    )
    path = tmp_path / f"paint{suffix}"
    toytree.save(canvas, path)
    pixels = _export_pixels(path)

    def check(x, y, color, alpha):
        # Poppler composites onto white. Compare the same background everywhere
        # and also require the native alpha channel where it is available.
        r, g, b, a = pixels[round(y), round(x)]
        expected = np.array(color) * alpha + (1 - alpha)
        actual = np.array([r, g, b]) * a + (1 - a)
        # Allow subpixel sampling and 8-bit rounding inside the painted region.
        np.testing.assert_allclose(actual, expected, atol=4 / 255, err_msg=str((x, y)))
        if suffix != ".pdf":
            assert a == pytest.approx(alpha, abs=2 / 255)

    for tip, (color, alpha) in enumerate(
        [((0, 1, 0), 0.5), ((1, 0, 0), 0), ((0, 0, 1), 1)]
    ):
        check(axes.project("x", 0) + 34, axes.project("y", tip), color, alpha)

    # The border stays opaque even when the gradient fill is translucent.
    check(axes.project("x", -0.5), axes.project("y", -1) - 14, (0, 1, 0), 1)

    # The same ramp on the scale and the branches must preserve both endpoint
    # alphas, then apply the independent fill, group or path opacity once.
    for fraction in (0.25, 0.5, 0.75):
        rgb = (1 - fraction, 0, fraction)
        alpha = 0.25 + 0.5 * fraction
        x = axes.project("x", -0.5) + 280 * (fraction - 0.5)
        check(x, axes.project("y", -1), rgb, alpha * 0.5)
        for tip, factor in enumerate(np.broadcast_to(opacity, (3,))):
            x = axes.project("x", fraction - 1)
            y = axes.project("y", 1 + fraction * (tip - 1))
            check(x, y, rgb, alpha * factor)


def test_save_pdf_png_gradient_edges_render_nonblank(
    tmp_path: Path,
    gradient_canvas_factory: Callable[[], object],
) -> None:
    """Gradient edge annotations export cleanly through CairoSVG."""
    canvas = gradient_canvas_factory()
    pdf_path = tmp_path / "gradient.pdf"
    png_path = tmp_path / "gradient.png"

    toytree.save(canvas, pdf_path, backend="cairosvg")
    toytree.save(canvas, png_path, backend="cairosvg")

    _assert_pdf_written(pdf_path)
    stats = _png_stats(png_path)
    assert stats["alpha_max"] == 255
    assert stats["unique_colors"] >= 10


def test_save_pdf_png_tip_paths_and_labels_render_nonblank(
    tmp_path: Path,
    make_unittree: Callable[..., toytree.ToyTree],
) -> None:
    """Path-heavy annotations and dense labels render to CairoSVG outputs."""
    tree = make_unittree(16, seed=321)
    canvas, axes, _ = tree.draw(
        layout="r",
        width=700,
        tip_labels_align=True,
        tip_labels_style={"font-size": 11},
    )
    ends = np.linspace(5.0, 55.0, tree.ntips)
    spans = np.arange(tree.ntips, dtype=float)
    tree.annotate.add_tip_paths(
        axes,
        spans=spans,
        ends=ends,
        color="royalblue",
        opacity=0.6,
        depth=40,
    )

    pdf_path = tmp_path / "tip-paths.pdf"
    png_path = tmp_path / "tip-paths.png"
    toytree.save(canvas, pdf_path, backend="cairosvg")
    toytree.save(canvas, png_path, backend="cairosvg")

    _assert_pdf_written(pdf_path)
    stats = _png_stats(png_path)
    assert stats["alpha_max"] == 255
    assert stats["unique_colors"] >= 10
