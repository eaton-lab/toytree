"""Release cleanup preserves streams, checkpoints and the research boundary."""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

import toytree
from tests.pcm.test_threshold_execution import assert_identical
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.pcm.src.threshold.fit_discrete_threshold_mcmc import _fit
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold.fit import _fit as archived_fit


def model_case():
    """Exercise missing data, a contracted edge and a nonroot subtree."""
    tree = toytree.tree("(((a:0,b:.3):.2,c:.7):.4,d:1.2);")
    return ThresholdTreeModel(tree, pd.Series([0, 1, 2, None]), 3)


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_cleanup_resumes_existing_supported_checkpoints(tmp_path, sampler):
    """A pre-cleanup checkpoint continues as exactly the same supported chain."""
    model = model_case()
    controls = dict(nchains=2, burnin=21, thin=3, sampler=sampler)
    expected = archived_fit(model, nsteps=137, seed=117, **controls)
    archived_fit(
        model,
        nsteps=83,
        seed=117,
        storage_path=tmp_path,
        checkpoint_interval=7,
        **controls,
    )
    actual = _fit(
        model,
        nsteps=137,
        seed=None,
        storage_path=tmp_path,
        resume=True,
        njobs=2,
        **controls,
    )
    assert_identical(actual, expected)
    assert actual.execution_provenance == expected.execution_provenance


@pytest.mark.parametrize(
    "name,value",
    [
        ("_collapsed_terminal", True),
        ("_collapsed_geometry", object()),
        ("_subtree_schedule", "uniform4"),
        ("_subtree_pools", ()),
        ("_joint_move_schedule", ("scale",)),
    ],
)
def test_retired_controls_cannot_silently_change_the_public_target(
    tmp_path, name, value
):
    """Fail before allocating storage when an old private caller requests a kernel."""
    model = model_case()
    setattr(model, name, value)
    destination = tmp_path / "new"
    with pytest.raises(ToytreeError, match="archived"):
        _fit(model, 2, 100, 20, 1, 5, storage_path=destination)
    assert not destination.exists()


def test_research_checkpoint_cannot_be_resumed_by_supported_dispatch(tmp_path):
    """Rejected experimental provenance leaves the original manifest untouched."""
    model = model_case()
    model._collapsed_terminal = True
    archived_fit(model, 2, 83, 21, 3, 17, storage_path=tmp_path)
    manifest = tmp_path / "manifest.json"
    original = manifest.read_bytes()
    del model._collapsed_terminal
    with pytest.raises(ToytreeError, match="Cannot resume"):
        _fit(model, 2, 137, 21, 3, None, storage_path=tmp_path, resume=True)
    assert manifest.read_bytes() == original


def test_public_fit_does_not_import_research_or_optional_backends():
    """Normal inference works with research, Pyro and Torch imports prohibited."""
    code = """
import importlib.abc
import sys
class RejectResearch(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in {'validation', 'pyro', 'torch'}:
            raise AssertionError('Unexpected dependency: ' + fullname)
sys.meta_path.insert(0, RejectResearch())
import pandas as pd
import toytree
fit = toytree.tree('(a:1,b:1);').pcm.fit_discrete_threshold_mcmc(
    pd.Series([0, 1]), 2, nchains=2, nsteps=30, burnin=10, seed=5,
)
assert fit.complete
"""
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True)


def test_research_sources_are_included_in_new_study_provenance():
    """Moving numerical code out of the wheel must not weaken study identities."""
    from validation.pcm_inference.compare_threshold_samplers import source_provenance

    sources = source_provenance()["source_files"]
    prefix = "validation/pcm_inference/research/threshold/"
    assert prefix + "_threshold_sampler.py" in sources
    assert prefix + "_threshold_pruning_sampler.py" in sources
    assert prefix + "_threshold_pyro.py" in sources
    assert "toytree/pcm/src/traits/_threshold_pyro.py" not in sources
    snapshot = json.loads(
        (Path(__file__).parents[2] / prefix / "snapshot.json").read_text()
    )
    assert len(snapshot["original_sha256"]) == 8


def test_threshold_pyro_rejects_ou_before_loading_optional_backend(monkeypatch):
    """The BM-only prototype must not evaluate an OU model as Brownian motion."""
    from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel
    from validation.pcm_inference.research.threshold import _threshold_pyro as adapter

    model = OUThresholdTreeModel(
        toytree.tree("(a:1,b:1);"), pd.Series([0, 1]), 2, alpha=0.7
    )

    def forbidden():
        pytest.fail("Unsupported models must fail before importing Pyro or Torch")

    monkeypatch.setattr(adapter, "optional_pyro", forbidden)
    with pytest.raises(TypeError, match="BM threshold models only"):
        adapter.ThresholdNUTSAdapter(model)
