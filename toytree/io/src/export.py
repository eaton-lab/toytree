"""Opt-in diagnostics for the CairoSVG export path."""

from __future__ import annotations

import sys
import xml.etree.ElementTree as xml
from io import BytesIO
from pathlib import Path
from typing import Any

from toytree.io.src.save import _select_pdf_png_backend


def _missing_glyphs(cairo, family: str, text: str) -> list[str]:
    """Check the actual font Cairo resolves, including any substitution."""
    context = cairo.Context(cairo.ImageSurface(cairo.FORMAT_ARGB32, 1, 1))
    context.select_font_face(family)
    context.set_font_size(20)
    font = context.get_scaled_font()
    missing = []
    # CairoSVG draws one character at a time. Index zero is .notdef, which
    # can paint a perfectly visible rectangle even when the letter is absent.
    for char in dict.fromkeys(text):
        if not char.isspace():
            glyphs = font.text_to_glyphs(0, 0, char, with_clusters=False)
            if not glyphs or glyphs[0][0] == 0:
                missing.append(char)
    return missing


def check_export_dependencies(
    font_family: str = "Helvetica", text: str = "Alpha Beta 0123"
) -> dict[str, Any]:
    """Check CairoSVG, native Cairo, and text rendering for PNG and PDF.

    Parameters
    ----------
    font_family : str
        A single font family. Cairo may substitute an installed font.
    text : str
        A sample label. Supply characters used in your own tip labels to
        check whether the resolved font has glyphs for them.

    Returns
    -------
    dict
        ``ok`` indicates that Cairo found all sampled glyphs and produced
        both formats. ``cairosvg`` and ``cairo`` give the loaded versions.
        ``missing_glyphs`` lists missing characters for ``font_family``.
        ``png`` and ``pdf`` report individual conversion results. Unchecked
        values are None. ``errors`` lists problems and suggested remedies.

    Notes
    -----
    The check uses an in-memory text sample. It tests PNG ink and PDF
    generation, not the layout of a specific figure. It does not test the
    legacy ReportLab fallback. HTML and SVG work independently of Cairo.
    On Linux with conda, the first check or Cairo export may populate
    the environment's Fontconfig cache.

    Examples
    --------
    >>> report = toytree.io.check_export_dependencies(text="Taxon_1")
    >>> print(report["errors"])
    """
    if (
        not isinstance(font_family, str)
        or not font_family.strip()
        or "," in font_family
    ):
        raise ValueError("Provide a single nonempty font family.")
    if not isinstance(text, str) or not text.strip():
        raise ValueError("Provide a nonempty sample label.")
    family = font_family.strip()
    errors: list[str] = []
    report = dict(
        ok=False,
        cairosvg=None,
        cairo=None,
        font_family=family,
        missing_glyphs=None,
        png=None,
        pdf=None,
        errors=errors,
    )
    try:
        _, converter, _ = _select_pdf_png_backend("cairosvg")
    except ImportError as exc:
        errors.append(str(exc))
        return report

    cairo = converter.surface.cairo
    report["cairosvg"] = converter.__version__
    report["cairo"] = cairo.cairo_version_string()
    try:
        missing = _missing_glyphs(cairo, family, text)
    except (cairo.Error, OSError, ValueError) as exc:
        errors.append(f"Could not resolve {family}: {exc}")
        return report
    report["missing_glyphs"] = missing
    if missing:
        message = (
            f"Missing glyphs in {family}: {missing!r}. "
            "Try a font covering these characters."
        )
        if (
            sys.platform.startswith("linux")
            and (Path(sys.prefix) / "conda-meta").is_dir()
        ):
            message += (
                " If ordinary letters are missing, activate the conda environment, "
                'run `XDG_CACHE_HOME="$CONDA_PREFIX/.cache" '
                '"$CONDA_PREFIX/bin/fc-cache" -f` and restart Python.'
            )
        errors.append(message)

    svg = xml.Element(
        "svg", width="320", height="48", xmlns="http://www.w3.org/2000/svg"
    )
    xml.SubElement(
        svg,
        "text",
        x="8",
        y="32",
        attrib={
            "font-family": family,
            "font-size": "20",
        },
    ).text = text.strip()[:24]
    sample = xml.tostring(svg, encoding="utf-8")
    try:
        from PIL import Image

        with Image.open(BytesIO(converter.svg2png(bytestring=sample))) as image:
            report["png"] = image.convert("RGBA").getchannel("A").getbbox() is not None
        if not report["png"]:
            errors.append("CairoSVG produced a blank PNG label.")
    except Exception as exc:
        report["png"] = False
        errors.append(f"PNG rendering failed: {exc}")
    try:
        pdf = converter.svg2pdf(bytestring=sample)
        report["pdf"] = pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")
        if not report["pdf"]:
            errors.append("CairoSVG produced an incomplete PDF.")
    except Exception as exc:
        report["pdf"] = False
        errors.append(f"PDF rendering failed: {exc}")
    report["ok"] = not errors
    return report
