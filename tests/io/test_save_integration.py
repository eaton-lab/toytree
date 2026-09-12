#!/usr/bin/env python

"""Integration tests for CairoSVG-backed save() export."""

from __future__ import annotations

import re
import shutil
import subprocess
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
import toyplot.svg

import toytree

pytest.importorskip("cairosvg")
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
    if suffix == ".pdf":
        pdftoppm = shutil.which("pdftoppm")
        if pdftoppm is None:
            pytest.skip("PDF pixel checks require Poppler pdftoppm")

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
        raster_stem = tmp_path / "pdf-raster"
        subprocess.run(
            [
                pdftoppm,
                "-png",
                "-r",
                "96",
                "-singlefile",
                str(output),
                str(raster_stem),
            ],
            check=True,
            capture_output=True,
        )
        output = raster_stem.with_suffix(".png")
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
