"""Explicit search policy isolation and compatibility with legacy selection."""

import asyncio
import os
from dataclasses import FrozenInstanceError

import numpy as np
import pytest

import toytree
from toytree.infer.src._shared._sequence_search_config import (
    SearchConfig,
    search_configuration,
    setting,
)
from toytree.utils import ToytreeError


def test_snapshot_and_nested_failure(monkeypatch):
    """Snapshots own policy and restore nested scopes after failed fits."""
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numpy")
    monkeypatch.setenv("TOYTREE_NNI_STRATEGY", "checked")
    config = SearchConfig.current()
    monkeypatch.setenv("TOYTREE_NNI_BACKEND", "numba")
    before = dict(os.environ)
    with search_configuration(config):
        assert setting("nni_backend") == "numpy"
        assert SearchConfig.current() is config
        with pytest.raises(RuntimeError):
            with search_configuration(SearchConfig(nni_backend="numba")):
                assert setting("nni_backend") == "numba"
                raise RuntimeError("fit failed")
        assert setting("nni_backend") == "numpy"
    assert setting("nni_backend") == "numba"
    assert dict(os.environ) == before
    with pytest.raises(FrozenInstanceError):
        config.nni_backend = "numba"
    report = config.to_dict()
    report["nni_backend"] = "numba"
    assert config.nni_backend == "numpy"


def test_async_isolation():
    """Concurrent execution contexts cannot replace each other's policy."""

    async def worker(config):
        with search_configuration(config):
            await asyncio.sleep(0)
            return SearchConfig.current()

    async def run():
        return await asyncio.gather(
            worker(SearchConfig()),
            worker(SearchConfig(nni_backend="numba")),
        )

    first, second = asyncio.run(run())
    assert first.nni_backend == "numpy"
    assert second.nni_backend == "numba"


@pytest.mark.parametrize("field", list(SearchConfig().to_dict()))
def test_invalid_choice(field):
    """Reject unknown choices before starting work."""
    with pytest.raises(ToytreeError):
        SearchConfig(**{field: "invalid"})


def test_invalid_combination():
    """Reject incompatible selections and malformed context bindings."""
    with pytest.raises(ToytreeError, match="requires"):
        SearchConfig(nni_strategy="screen")
    with pytest.raises(TypeError):
        with search_configuration({}):
            pass


def test_explicit_backend_overrides_scope():
    """Reference calculations can explicitly select NumPy within fast scopes."""
    from toytree.infer.src.search._sequence_nni_backend import resolve_backend

    with search_configuration(SearchConfig(nni_backend="numba")):
        assert resolve_backend("numpy") == ("numpy", None)


def test_real_search_matches_legacy_acceleration(monkeypatch):
    """Scoped policies preserve accelerated search results and accounting."""
    pytest.importorskip("numba")
    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTACGT\n>b\nACGTACGA\n>c\nTCGTTCGT\n>d\nTCGTTCGA"
    )
    config = SearchConfig(
        pruning_backend="numba",
        nni_backend="numba",
        branch_backend="coordinate",
        nni_strategy="screen",
        nni_batching="compatible",
        joint_starts="first_verified",
    )
    before = tree.write()
    kwargs = dict(max_rounds=1, max_evaluations=10, full=True)
    with search_configuration(config):
        explicit = toytree.infer.search_sequence_tree(tree, alignment, **kwargs)
    for field, value in config.to_dict().items():
        monkeypatch.setenv("TOYTREE_" + field.upper(), value)
    legacy = toytree.infer.search_sequence_tree(tree, alignment, **kwargs)
    assert explicit["tree"].write(dist_formatter="%.17g") == legacy["tree"].write(
        dist_formatter="%.17g"
    )
    for key in (
        "log_likelihood",
        "full_refits",
        "proposals",
        "accepted_moves",
        "local_likelihood_evaluations",
        "full_likelihood_checks",
        "stop_reason",
    ):
        assert explicit[key] == legacy[key]
    with search_configuration(SearchConfig()):
        independent = toytree.infer.sequence_tree_loglikelihood(
            explicit["tree"], alignment
        )
    np.testing.assert_allclose(explicit["log_likelihood"], independent, atol=1e-8)
    assert tree.write() == before
