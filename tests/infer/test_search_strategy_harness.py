"""Ensure study deadlines retain incumbents without admitting pending trials."""

import importlib.util
import signal
from pathlib import Path

import pytest

import toytree

pytest.importorskip("resource")
if not hasattr(signal, "SIGALRM"):
    pytest.skip(
        "The validation deadline harness requires POSIX timers.",
        allow_module_level=True,
    )

PATH = Path(__file__).parents[2] / "validation/search_strategy_comparison/study.py"
spec = importlib.util.spec_from_file_location("strategy_study", PATH)
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


@pytest.mark.parametrize("strategy", ["single", "fixed", "adaptive"])
def test_deadline_retains_only_verified_incumbent_and_restores_hooks(
    monkeypatch, strategy
):
    """Deliver the deadline signal during a local proposal after the initial fit."""
    tree = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = tree.pcm.simulate_sequence_alignment(100, seed=18)
    original = study.LocalNNI.fit

    def slow(*args, **kwargs):
        signal.raise_signal(signal.SIGALRM)
        return original(*args, **kwargs)

    monkeypatch.setattr(study.LocalNNI, "fit", slow)
    monkeypatch.setitem(study.LIMITS, 6, (120, 60, 60))
    config = dict(n=6, budget="elapsed", strategy=strategy, seed=1)
    row = study.search_run(tree, alignment, None, config)
    assert row["status"] == "deadline"
    assert not row["complete"]
    assert row["full_refits"] == 1
    assert row["proposals"] == 1
    assert "score" in row
    assert row["topology"] == tree.get_topology_id()
    assert study.LocalNNI.fit is slow
    assert signal.getitimer(signal.ITIMER_REAL) == (0.0, 0.0)
    score = toytree.infer.sequence_tree_loglikelihood(
        toytree.tree(row["tree"]), alignment
    )
    assert score == pytest.approx(row["score"], abs=1e-7)


def test_empty_deadline_does_not_fabricate_incumbent(monkeypatch):
    """A deadline before fitting produces an explicit missing result."""
    tree = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = tree.pcm.simulate_sequence_alignment(100, seed=18)
    monkeypatch.setitem(study.LIMITS, 6, (120, 60, 60))

    def interrupt_initial(*args, **kwargs):
        signal.raise_signal(signal.SIGALRM)

    monkeypatch.setattr(study.sequence_search, "fit_sequence_tree", interrupt_initial)
    row = study.search_run(
        tree, alignment, None, dict(n=6, budget="elapsed", strategy="single", seed=1)
    )
    assert row["status"] == "deadline"
    assert row["no_incumbent"]
    assert "score" not in row
