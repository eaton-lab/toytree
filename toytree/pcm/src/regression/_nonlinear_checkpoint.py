"""Trusted nonlinear checkpoint I/O and narrowly verified source migrations."""

import os
import pickle
import platform
import tempfile
from pathlib import Path

import numpy as np
import scipy

from toytree.utils import ToytreeError


def environment():
    """Return identities relevant to exact continuation, loading no optional backend."""
    from importlib.metadata import version

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pandas": version("pandas"),
        "torch": version("torch"),
        "pyro-ppl": version("pyro-ppl"),
        "machine": platform.machine(),
        "system": platform.system(),
    }


class _CheckpointUnpickler(pickle.Unpickler):
    """Remap the one legacy PCM class persisted by the supported checkpoint format."""

    def find_class(self, module, name):
        if (module, name) == (
            "toytree.pcm.src.phylolinalg._pgls_hierarchical_data",
            "AssayData",
        ):
            from ._pgls_hierarchical_data import AssayData

            return AssayData
        return super().find_class(module, name)


def load_checkpoint(path):
    """Load a TRUSTED local checkpoint; this is not a safe reader for arbitrary pickle."""
    with Path(path).open("rb") as stream:
        checkpoint = _CheckpointUnpickler(stream).load()
    if (
        not isinstance(checkpoint, dict)
        or checkpoint.get("format") != "toytree-nonlinear-v1"
    ):
        raise ToytreeError("Unsupported checkpoint.")
    return checkpoint


def save_checkpoint(checkpoint, path):
    """Atomically replace a checkpoint; clean up a partial write on failure."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=path.parent, prefix=path.name + ".", suffix=".tmp", delete=False
        ) as stream:
            temporary = Path(stream.name)
            pickle.dump(checkpoint, stream, protocol=5)
            stream.flush()
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def compatible(checkpoint, current_hashes):
    """Accept unchanged sources or one measured relocation, never arbitrary changes."""
    from ._checkpoint_migrations import (
        LEGACY_ENVIRONMENT,
        LEGACY_HASHES,
        RELOCATED_HASHES,
    )

    saved_hashes = checkpoint.get("source_hashes")
    current_environment = environment()
    if saved_hashes == current_hashes:
        return checkpoint.get("environment") == current_environment
    return (
        saved_hashes == LEGACY_HASHES
        and current_hashes == RELOCATED_HASHES
        and current_environment == LEGACY_ENVIRONMENT
        and checkpoint.get("environment", LEGACY_ENVIRONMENT) == LEGACY_ENVIRONMENT
    )
