"""Keep the first Linux conda Cairo lookup independent of stale user caches."""

from __future__ import annotations

import os
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory


@lru_cache(maxsize=1)
def _prepare_font_cache() -> None:
    """Warm conda's writable cache once, before Cairo first resolves text.

    Different Fontconfig builds can share a user cache that maps ordinary
    text to a decorative font. Ask the environment's own fc-match to do a
    normal lookup with an empty secondary cache. Its primary cache under
    the prefix persists. Only the child sees the temporary XDG setting.
    """
    if not sys.platform.startswith("linux"):
        return
    if {"FONTCONFIG_FILE", "FONTCONFIG_PATH", "FONTCONFIG_SYSROOT"} & os.environ.keys():
        return
    prefix = Path(sys.prefix)
    match = prefix / "bin/fc-match"
    cache = prefix / "var/cache/fontconfig"
    try:
        if not (
            (prefix / "conda-meta").is_dir()
            and match.is_file()
            and cache.is_dir()
            and os.access(cache, os.W_OK)
        ):
            return
        with TemporaryDirectory(prefix="toytree-fonts-") as tmp:
            subprocess.run(
                [str(match), "Helvetica"],
                env={**os.environ, "XDG_CACHE_HOME": tmp},
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=10,
                check=True,
            )
    except (OSError, subprocess.SubprocessError):
        # This optimization is optional. Cairo itself may render correctly
        # without the utility, e.g. on locked-down compute nodes.
        return
