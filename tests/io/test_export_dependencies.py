"""Exercise optional export checks and isolated Fontconfig initialization."""

import os
import subprocess
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

import toytree
from toytree.io.src import _fontconfig


@pytest.mark.parametrize("error", [ImportError("No CairoSVG"), OSError("No libcairo")])
def test_unavailable_export_backend_reports_install_help(error):
    """Both Python and native dependency failures should be interpretable."""
    with patch(
        "toytree.io.src.save.importlib",
        SimpleNamespace(import_module=Mock(side_effect=error)),
    ):
        report = toytree.io.check_export_dependencies()
    assert not report["ok"]
    assert report["png"] is report["pdf"] is report["missing_glyphs"] is None
    assert "toytree[export]" in report["errors"][0]
    assert "native Cairo" in report["errors"][0]


@pytest.mark.parametrize("kwargs", [{"font_family": " "}, {"text": ""}])
def test_invalid_probe_rejected_before_loading_backend(kwargs):
    """Do not mistake an empty sample for a rendering problem."""
    with pytest.raises(ValueError):
        toytree.io.check_export_dependencies(**kwargs)


@pytest.fixture
def font_environment(monkeypatch, tmp_path):
    """Stand in for a writable conda prefix without touching the real one."""
    (tmp_path / "conda-meta").mkdir()
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin/fc-match").touch()
    (tmp_path / "var/cache/fontconfig").mkdir(parents=True)
    monkeypatch.setattr(
        _fontconfig, "sys", SimpleNamespace(platform="linux", prefix=str(tmp_path))
    )
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "user-cache"))
    monkeypatch.delenv("FONTCONFIG_FILE", raising=False)
    monkeypatch.delenv("FONTCONFIG_PATH", raising=False)
    monkeypatch.delenv("FONTCONFIG_SYSROOT", raising=False)
    _fontconfig._prepare_font_cache.cache_clear()
    yield tmp_path
    _fontconfig._prepare_font_cache.cache_clear()


def test_only_first_cairo_export_prepares_private_cache(font_environment, tmp_path):
    """A temporary cache belongs to fc-match alone, even on lookup failure."""
    user_cache = os.environ["XDG_CACHE_HOME"]
    looked_up = []

    def lookup(cmd, **kwargs):
        assert cmd[0] == str(font_environment / "bin/fc-match")
        assert os.environ["XDG_CACHE_HOME"] == user_cache
        cache = Path(kwargs["env"]["XDG_CACHE_HOME"])
        assert cache.is_dir() and str(cache) != user_cache
        looked_up.append(cache)
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    renderer = SimpleNamespace(svg2png=Mock(), svg2pdf=Mock())
    canvas, _, _ = toytree.tree("(Alpha:1,Beta:1);").draw()
    with (
        patch.object(_fontconfig.subprocess, "run", side_effect=lookup),
        patch(
            "toytree.io.src.save.importlib",
            SimpleNamespace(import_module=Mock(return_value=renderer)),
        ),
    ):
        for suffix in ("html", "svg"):
            toytree.save(canvas, tmp_path / f"labels.{suffix}")
        assert not looked_up
        for suffix in ("png", "pdf"):
            toytree.save(canvas, tmp_path / f"labels.{suffix}")
    assert len(looked_up) == 1 and not looked_up[0].exists()
    renderer.svg2png.assert_called_once()
    renderer.svg2pdf.assert_called_once()
    assert os.environ["XDG_CACHE_HOME"] == user_cache


@pytest.mark.parametrize(
    "case",
    [
        "non-conda",
        "FONTCONFIG_FILE",
        "FONTCONFIG_PATH",
        "FONTCONFIG_SYSROOT",
        "read-only",
        "no-tool",
        "mac",
    ],
)
def test_skip_cache_lookup_outside_supported_environments(
    font_environment, case, monkeypatch
):
    """Leave other platforms, custom configurations and locked prefixes alone."""
    if case == "non-conda":
        (font_environment / "conda-meta").rmdir()
    elif case.startswith("FONTCONFIG_"):
        monkeypatch.setenv(case, "custom")
    elif case == "read-only":
        monkeypatch.setattr(_fontconfig.os, "access", lambda *args: False)
    elif case == "no-tool":
        (font_environment / "bin/fc-match").unlink()
    else:
        monkeypatch.setattr(_fontconfig.sys, "platform", "darwin")
    with patch.object(_fontconfig.subprocess, "run") as lookup:
        _fontconfig._prepare_font_cache()
    lookup.assert_not_called()
