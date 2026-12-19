"""Semantic sampling caches retain honest provenance across scorer revisions."""

import json
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from validation.pcm_simulation import run_simulation_analytic as runner

SUITE_SOURCE = """
import numpy as np
OFFSET = 0.4
CASES = {"one": {"sigma2": 1}}
def prepare(n):
    return np.full((n, 2), OFFSET)
def sample_case(name, nreplicates=3000, seed=10):
    return prepare(nreplicates)
def score_case(name, samples):
    return {"passed": True, "total": float(samples.sum())}
"""


@pytest.fixture
def fixture(tmp_path, monkeypatch):
    """Create a tiny source tree and instrumented public-sampling stand-in."""
    root = tmp_path / "repository"
    source = root / "validation/pcm_simulation/run_pgls_analytic.py"
    source.parent.mkdir(parents=True)
    source.write_text(SUITE_SOURCE)
    production = root / "toytree/model.py"
    production.parent.mkdir()
    production.write_text('"""Documentation."""\nRATE = 1\n')
    cache = tmp_path / "cache"
    calls = []

    def sample(name, n, seed):
        calls.append(name)
        return np.random.default_rng(seed).normal(size=(n, 2))

    module = SimpleNamespace(
        __file__=str(source),
        sample_case=sample,
        score_case=lambda name, x: dict(passed=True, total=float(x.sum())),
    )
    monkeypatch.setattr(runner, "ROOT", root)
    monkeypatch.setattr(runner, "load_suite", lambda suite: module)
    return SimpleNamespace(
        root=root,
        source=source,
        production=production,
        cache=cache,
        calls=calls,
        module=module,
    )


def specification(fixture):
    """Return the current semantic identity and original raw source evidence."""
    provenance = runner.sampling_provenance(fixture.module)
    spec = runner.task_spec("pgls", "one", 20, 31, provenance, {"sigma2": 1})
    return spec, provenance


def test_streams_stable_by_task_identity():
    """Selections and worker scheduling cannot alter a task's stream."""
    a = runner.task_seed(31, "pgls", "one")
    assert a == runner.task_seed(31, "pgls", "one")
    assert (
        len(
            {
                a,
                runner.task_seed(31, "pgls", "two"),
                runner.task_seed(31, "pglm", "one"),
            }
        )
        == 3
    )


def test_score_reuses_saved_draws_and_retains_original_raw_sources(fixture):
    """Changing only scoring logic reuses observations with truthful evidence."""
    spec, provenance = specification(fixture)
    runner.execute_task(spec, fixture.cache, "simulate", provenance)
    fixture.source.write_text(SUITE_SOURCE.replace('"passed": True', '"passed": False'))
    changed_spec, changed_provenance = specification(fixture)
    assert changed_spec == spec
    assert changed_provenance["source_sha256"] != provenance["source_sha256"]
    fixture.module.sample_case = lambda *args: pytest.fail("Scoring must not sample")
    _, result = runner.execute_task(
        changed_spec, fixture.cache, "score", changed_provenance
    )
    assert fixture.calls == ["one"]
    assert result["cache_reused"]
    assert result["sampling_provenance"]["source_sha256"] == provenance["source_sha256"]


def test_formatting_and_docstrings_preserve_sampling_identity(fixture):
    """Comments, whitespace, and documentation are excluded from semantic keys."""
    spec, _ = specification(fixture)
    fixture.source.write_text(
        '"""New module documentation."""\n'
        + SUITE_SOURCE.replace(
            "def prepare(n):\n",
            'def prepare( n ):\n    """New helper documentation."""\n',
        )
    )
    fixture.production.write_text('# A comment\n"""New docs."""\nRATE=1\n')
    assert specification(fixture)[0] == spec


@pytest.mark.parametrize(
    "change", ["sampler", "helper", "constant", "production", "configuration"]
)
def test_sampling_changes_reject_stale_caches(fixture, change):
    """Sampling code, transitive helpers, constants, and configurations matter."""
    spec, provenance = specification(fixture)
    runner.execute_task(spec, fixture.cache, "simulate", provenance)
    if change == "sampler":
        fixture.source.write_text(
            SUITE_SOURCE.replace(
                "return prepare(nreplicates)", "return prepare(nreplicates) * 2"
            )
        )
    elif change == "helper":
        fixture.source.write_text(
            SUITE_SOURCE.replace(
                "np.full((n, 2), OFFSET)", "np.full((n, 2), OFFSET + 1)"
            )
        )
    elif change == "constant":
        fixture.source.write_text(SUITE_SOURCE.replace("OFFSET = 0.4", "OFFSET = 0.8"))
    elif change == "production":
        fixture.production.write_text("RATE = 2\n")
    changed_spec, changed_provenance = specification(fixture)
    if change == "configuration":
        changed_spec["configuration"] = {"sigma2": 2}
    assert changed_spec != spec
    with pytest.raises(FileNotFoundError, match="Matching simulation cache missing"):
        runner.execute_task(changed_spec, fixture.cache, "score", changed_provenance)
    assert fixture.calls == ["one"]


def test_transitive_imported_helper_and_constant_change_invalidate(fixture):
    """Imported local helpers recursively include their constants and imports."""
    helper = fixture.source.with_name("helper.py")
    constants = fixture.source.with_name("constants.py")
    constants.write_text("OFFSET = 2\n")
    helper.write_text(
        "from .constants import OFFSET\n"
        "def prepare(n):\n    return n + OFFSET\n"
        "def score_only():\n    return 1\n"
    )
    fixture.source.write_text(
        "from .helper import prepare\n"
        "def sample_case(name,nreplicates,seed):\n"
        "    return prepare(nreplicates)\n"
        "def score_case(name,samples):\n    return {}\n"
    )
    spec, _ = specification(fixture)
    helper.write_text(helper.read_text().replace("return 1", "return 2"))
    assert specification(fixture)[0] == spec
    constants.write_text("OFFSET = 3\n")
    assert specification(fixture)[0] != spec


def legacy_cache(fixture):
    """Record a verified old-format cache and its contemporaneous snapshot."""
    snapshot = fixture.root.parent / "snapshot"
    shutil.copytree(fixture.root, snapshot)
    # Runtime versions beyond the old format are explicitly supplemented.
    (snapshot / "environment.json").write_text(
        json.dumps(
            dict(
                versions=runner.runtime_versions(),
                note="Captured during original active sampling",
            )
        )
    )
    sources = runner.source_provenance(fixture.module)
    current, _ = specification(fixture)
    old = {key: value for key, value in current.items() if key != "sampling_digest"}
    old.update(cache_version=1, source_digest=runner.digest_json(sources))
    old["versions"] = {
        key: value
        for key, value in old["versions"].items()
        if key not in {"pandas", "patsy"}
    }
    fixture.cache.mkdir()
    path = fixture.cache / f"pgls-one-{runner.digest_json(old)[:20]}.npz"
    with path.open("wb") as stream:
        np.savez_compressed(
            stream,
            samples=np.arange(40).reshape(20, 2),
            spec=json.dumps(old),
            sampling_seconds=7.0,
        )
    return snapshot, old, sources


def test_verified_legacy_migration_preserves_historical_provenance(
    fixture, monkeypatch
):
    """Explicit migration validates old source hashes and current sampler syntax."""
    snapshot, old, original = legacy_cache(fixture)
    # The runner path is outside this small fixture; supply a representative one.
    monkeypatch.setattr(runner, "__file__", str(fixture.source.with_name("runner.py")))
    fixture.source.write_text(SUITE_SOURCE.replace('"passed": True', '"passed": False'))
    spec, provenance = specification(fixture)
    fixture.module.sample_case = lambda *args: pytest.fail("Migration must not sample")
    _, result = runner.execute_task(spec, fixture.cache, "score", provenance, snapshot)
    assert result["cache_reused"] and result["total"] == 780
    recorded = result["sampling_provenance"]
    assert recorded["source_sha256"] == original
    assert recorded["legacy_spec"] == old
    assert recorded["supplemented_environment_snapshot"]["versions"] == spec["versions"]
    assert fixture.calls == []


@pytest.mark.parametrize(
    "defect", ["snapshot", "current_sampler", "environment", "configuration"]
)
def test_legacy_migration_rejects_unverified_relabeling(fixture, defect):
    """Historical hashes, sampler identity, runtime, and task inputs must agree."""
    snapshot, _, _ = legacy_cache(fixture)
    if defect == "snapshot":
        (snapshot / fixture.source.relative_to(fixture.root)).write_text(
            SUITE_SOURCE + "# Changed after recording\n"
        )
    elif defect == "current_sampler":
        fixture.source.write_text(SUITE_SOURCE.replace("OFFSET = 0.4", "OFFSET = 2"))
    elif defect == "environment":
        environment = json.loads((snapshot / "environment.json").read_text())
        environment["versions"]["patsy"] = "different"
        (snapshot / "environment.json").write_text(json.dumps(environment))
    spec, provenance = specification(fixture)
    if defect == "configuration":
        spec["configuration"] = {"sigma2": 3}
    with pytest.raises((ValueError, FileNotFoundError)):
        runner.execute_task(spec, fixture.cache, "score", provenance, snapshot)
    assert fixture.calls == []


def test_documentation_is_excluded_from_source_provenance():
    """Notebook and Markdown edits cannot invalidate expensive simulations."""
    module = runner.load_suite("threshold")
    paths = runner.source_provenance(module)
    assert all(not p.startswith("docs/") for p in paths)
    assert "toytree/pcm/src/simulation/sim_discrete_threshold.py" in paths


def test_unused_invalid_production_draft_is_conservatively_fingerprinted(fixture):
    """Non-imported syntax-incomplete repository drafts still invalidate by bytes."""
    draft = fixture.production.with_name("unused_draft.py")
    draft.write_text("if __name__ == '__main__':\n    # unfinished draft\n")
    spec, _ = specification(fixture)
    draft.write_text("if __name__ == '__main__':\n    # changed draft\n")
    assert specification(fixture)[0] != spec


def test_source_mutation_during_sampling_never_publishes_cache(fixture):
    """A source edit while generating observations rejects the unpublished task."""
    spec, provenance = specification(fixture)

    def mutate(name, nreplicates, seed):
        fixture.production.write_text("RATE = 99\n")
        return np.zeros((nreplicates, 2))

    fixture.module.sample_case = mutate
    with pytest.raises(RuntimeError, match="Source changed during sampling"):
        runner.execute_task(spec, fixture.cache, "simulate", provenance)
    assert not list(fixture.cache.glob("*.npz"))


def test_simulate_only_stage_still_checks_final_source_stability(fixture, monkeypatch):
    """Simulate-only must not return success before verifying source stability."""
    from concurrent.futures import ThreadPoolExecutor

    fixture.module.CASES = {"one": {"sigma2": 1}}
    monkeypatch.setattr(runner, "ProcessPoolExecutor", ThreadPoolExecutor)

    def completed_then_edited(*args):
        fixture.production.write_text("RATE = 99\n")
        return "pgls", dict(case="one", cache_reused=True, sampling_seconds=0.0)

    monkeypatch.setattr(runner, "execute_task", completed_then_edited)
    with pytest.raises(RuntimeError, match="Source changed during sampling"):
        runner.main(
            [
                "--suite",
                "pgls",
                "--stage",
                "simulate",
                "--workers",
                "1",
                "--nreplicates",
                "2",
                "--cache-dir",
                str(fixture.cache),
            ]
        )


def test_scoring_local_reference_hashes_are_separate_from_sampling(fixture):
    """An imported scoring helper is evidence without invalidating saved draws."""
    reference = fixture.source.with_name("score_reference.py")
    reference.write_text("def reference(samples):\n    return 1\n")
    fixture.source.write_text(
        "from .score_reference import reference\n"
        + SUITE_SOURCE.replace(
            'return {"passed": True, "total": float(samples.sum())}',
            'return {"passed": True, "total": reference(samples)}',
        )
    )
    spec, _ = specification(fixture)
    original = runner.scoring_provenance(fixture.module)
    reference.write_text("def reference(samples):\n    return 2\n")
    changed = runner.scoring_provenance(fixture.module)
    assert changed != original
    assert specification(fixture)[0] == spec
    assert str(reference.relative_to(fixture.root)) in changed
