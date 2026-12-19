"""Public API, lazy loading, and supported checkpoint migration contracts."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

import toytree

ROOT = Path(__file__).resolve().parents[2]


def test_public_registry_has_no_duplicate_names():
    """One data-only registry owns every public name and imports no backend."""
    from toytree.pcm._registry import MODULE_EXPORTS

    names = [name for exports in MODULE_EXPORTS.values() for name in exports]
    assert len(names) == len(set(names))
    assert names == toytree.pcm.__all__
    code = """
import sys
class NoBackend:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in ('torch', 'pyro'):
            raise AssertionError('optional backend imported: ' + fullname)
sys.meta_path.insert(0, NoBackend())
import toytree
assert not any(k.startswith('toytree.pcm.src.regression') for k in sys.modules)
for name in toytree.pcm.__all__:
    getattr(toytree.pcm, name)
"""
    subprocess.run([sys.executable, "-c", code], check=True, cwd=ROOT)


def test_legacy_nonlinear_checkpoint_continuation(tmp_path):
    """Every saved draw equals the uninterrupted pre-relocation run."""
    pytest.importorskip("pyro")
    from toytree.pcm.src.regression._checkpoint_migrations import LEGACY_ENVIRONMENT
    from toytree.pcm.src.regression._nonlinear_checkpoint import environment
    from validation.pcm_cleanup.checkpoints import nonlinear

    if environment() != LEGACY_ENVIRONMENT:
        pytest.skip("Exact legacy continuation requires the captured environment.")
    import shutil

    fixture = ROOT / "validation/pcm_cleanup/checkpoint_fixtures"
    shutil.copytree(fixture, tmp_path, dirs_exist_ok=True)
    nonlinear(tmp_path, "verify")


def test_checkpoint_migration_rejects_unknown_sources_and_environment():
    """The migration cannot authorize later source changes or other runtimes."""
    pytest.importorskip("pyro")
    from toytree.pcm.src.regression._checkpoint_migrations import (
        LEGACY_ENVIRONMENT,
        LEGACY_HASHES,
        RELOCATED_HASHES,
    )
    from toytree.pcm.src.regression._nonlinear_checkpoint import compatible

    checkpoint = dict(source_hashes=LEGACY_HASHES, environment=LEGACY_ENVIRONMENT)
    assert not compatible(checkpoint, dict(RELOCATED_HASHES, unexpected="changed"))
    assert not compatible(dict(checkpoint, source_hashes={}), RELOCATED_HASHES)
    assert not compatible(dict(checkpoint, environment={}), RELOCATED_HASHES)


def test_threshold_checkpoint_continuation(tmp_path):
    """Legacy BM/OU Gibbs and blocked files preserve exact serial/parallel draws."""
    import shutil

    from validation.pcm_cleanup.checkpoints import threshold

    fixture = ROOT / "validation/pcm_cleanup/checkpoint_fixtures"
    shutil.copytree(fixture, tmp_path, dirs_exist_ok=True)
    # The runner itself checks the captured sampler and numeric environment.
    manifest = json.loads((tmp_path / "BM-gibbs/manifest.json").read_text())
    from toytree.pcm.src.threshold._threshold_execution import provenance

    # Environment mismatch must remain an error in the production loader; tests
    # using frozen fixtures are meaningful only on that recorded environment.
    if manifest.get("environment") != provenance("gibbs"):
        pytest.skip("Exact legacy continuation requires the captured environment.")
    threshold(tmp_path, "verify")


def test_atomic_checkpoint_failure_keeps_previous_file(tmp_path, monkeypatch):
    """A failed write removes its temporary file and preserves the old checkpoint."""
    from toytree.pcm.src.regression import _nonlinear_checkpoint as store

    path = tmp_path / "state.pkl"
    path.write_bytes(b"previous")

    def fail(*args, **kwargs):
        raise OSError("interrupted write")

    monkeypatch.setattr(store.pickle, "dump", fail)
    with pytest.raises(OSError, match="interrupted"):
        store.save_checkpoint({}, path)
    assert path.read_bytes() == b"previous"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["state.pkl"]
