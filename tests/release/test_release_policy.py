"""Release identity, artifact, and publication boundaries."""

import importlib.util
import io
import json
import subprocess
import tarfile
import zipfile
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "release_tools", ROOT / "scripts/release_tools.py"
)
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


@pytest.mark.parametrize(
    "version,pre",
    [
        ("4.0.0a1", True),
        ("4.0.0b2", True),
        ("4.0.0rc1", True),
        ("4.0.0", False),
        ("4.1.2", False),
    ],
)
@pytest.mark.parametrize("prefix", ["", "v"])
def test_release_channel_is_derived_from_package_version(version, pre, prefix):
    result = release.classify_tag(prefix + version, version)
    assert result["prerelease"] is pre
    assert result["publish_stable_docs"] is (not pre)


@pytest.mark.parametrize(
    "tag",
    [
        "4.0.0.dev1",
        "v4.0.0.post1",
        "4.0.0+local",
        "4.0",
        "4.0.0beta1",
        "4.0.0a01",
        "04.0.0",
        "3.0.11",
        "main",
        "4.0.0\n",
        "--help",
    ],
)
def test_nonrelease_and_ambiguous_tags_are_rejected(tag):
    with pytest.raises(ValueError):
        release.classify_tag(tag, tag.removeprefix("v"))


def test_mismatched_source_and_tag_is_rejected():
    with pytest.raises(ValueError, match="does not match"):
        release.classify_tag("4.0.0b1", "4.0.0.dev1")


def test_tag_must_exist_and_point_to_clean_candidate(tmp_path):
    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=tmp_path, check=True, capture_output=True, text=True
        )

    git("init")
    git("config", "user.name", "Release test")
    git("config", "user.email", "release-test@example.invalid")
    package = tmp_path / "toytree"
    package.mkdir()
    init = package / "__init__.py"
    init.write_text('__version__ = "4.0.0b1"\n')
    git("add", "toytree")
    git("commit", "-m", "fixture")
    git("tag", "4.0.0b1")
    assert release.validate_candidate(tmp_path, "4.0.0b1")["prerelease"]
    init.write_text('__version__ = "4.0.0b1"\n# changed\n')
    with pytest.raises(ValueError, match="modified"):
        release.validate_candidate(tmp_path, "4.0.0b1")
    git("add", "toytree")
    git("commit", "-m", "different commit")
    with pytest.raises(ValueError, match="does not match the requested tag"):
        release.validate_candidate(tmp_path, "4.0.0b1")


def artifacts(
    path,
    embedded="4.0.0b1",
    extra=None,
    *,
    license_fields="License-Expression: BSD-3-Clause",
    omit=None,
):
    """Write a matching wheel and source archive with controlled metadata."""
    metadata = (
        f"Name: toytree\nVersion: {embedded}\n"
        f"{license_fields}\nLicense-File: LICENSE.txt\n"
    ).encode()
    notice = (ROOT / "LICENSE.txt").read_bytes()
    with zipfile.ZipFile(path / "toytree-4.0.0b1-py3-none-any.whl", "w") as z:
        z.writestr("toytree-4.0.0b1.dist-info/METADATA", metadata)
        if omit != "wheel":
            z.writestr("toytree-4.0.0b1.dist-info/licenses/LICENSE.txt", notice)
        z.writestr("toytree/__init__.py", '__version__ = "4.0.0b1"')
        if extra:
            z.writestr(extra, "generated")
    with tarfile.open(path / "toytree-4.0.0b1.tar.gz", "w:gz") as t:
        info = tarfile.TarInfo("toytree-4.0.0b1/PKG-INFO")
        info.size = len(metadata)
        t.addfile(info, io.BytesIO(metadata))
        if omit != "sdist":
            info = tarfile.TarInfo("toytree-4.0.0b1/LICENSE.txt")
            info.size = len(notice)
            t.addfile(info, io.BytesIO(notice))


@pytest.mark.parametrize("omit", ["wheel", "sdist"])
def test_distribution_must_include_license_text(tmp_path, omit):
    """Each archive must ship the license file it declares."""
    artifacts(tmp_path, omit=omit)
    with pytest.raises(ValueError, match="LICENSE.txt"):
        release.check_distributions(tmp_path, "4.0.0b1")


@pytest.mark.parametrize(
    "license_fields",
    [
        "License-Expression: GPL-3.0-only",
        "License-Expression: BSD-3-Clause\nLicense-Expression: GPL-3.0-only",
        "License-Expression: BSD-3-Clause\nLicense: GPL-3.0-only",
        "License-Expression: BSD-3-Clause\n"
        "Classifier: License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
    ],
)
def test_distribution_rejects_conflicting_license_metadata(tmp_path, license_fields):
    """Reject stale GPL metadata even if the first expression is correct."""
    artifacts(tmp_path, license_fields=license_fields)
    with pytest.raises(ValueError, match="BSD-3-Clause"):
        release.check_distributions(tmp_path, "4.0.0b1")


def test_distribution_filenames_and_embedded_versions_must_match(tmp_path):
    artifacts(tmp_path)
    assert release.check_distributions(tmp_path, "4.0.0b1")["version"] == "4.0.0b1"
    artifacts(tmp_path, embedded="4.0.0")
    with pytest.raises(ValueError, match="Embedded"):
        release.check_distributions(tmp_path, "4.0.0b1")


def test_generated_site_cannot_enter_wheel(tmp_path):
    artifacts(tmp_path, extra="site/index.html")
    with pytest.raises(ValueError, match="Unexpected wheel content"):
        release.check_distributions(tmp_path, "4.0.0b1")


def workflow(name):
    # BaseLoader preserves the Actions 'on' key instead of YAML 1.1 boolean True.
    return yaml.load(
        (ROOT / ".github/workflows" / name).read_text(), Loader=yaml.BaseLoader
    )


def test_no_automatic_publish_path_remains():
    release_flow = workflow("release.yml")
    assert (
        release_flow["on"]["workflow_dispatch"]["inputs"]["publish"]["default"]
        == "false"
    )
    publish = release_flow["jobs"]["publish"]
    assert set(publish["needs"]) == {"candidate", "checks"}
    assert "github.event_name == 'workflow_dispatch'" in publish["if"]
    assert "inputs.publish == true" in publish["if"]
    assert "vars.TOYTREE_PUBLISH_ENABLED == 'true'" in publish["if"]
    assert publish["environment"] == "pypi"
    assert (
        release_flow["jobs"]["checks"]["with"]["ref"]
        == "${{ needs.candidate.outputs.commit }}"
    )
    for name in ("pypi-publish.yml", "tag-to-release.yml", "mkdocs.yml", "demo.yml"):
        assert not (ROOT / ".github/workflows" / name).exists()


def test_publisher_uses_audited_oidc_release_without_static_credentials():
    publish = workflow("release.yml")["jobs"]["publish"]
    assert publish["permissions"]["id-token"] == "write"
    publisher = next(
        s for s in publish["steps"]
        if s.get("uses", "").startswith("pypa/gh-action-pypi-publish@")
    )
    # Audited upstream v1.14.3. A valid SHA alone does not establish OIDC support:
    # the previous 2021 pin silently attempted legacy token authentication.
    assert publisher["uses"] == (
        "pypa/gh-action-pypi-publish@7245906fb61fa33a13554f9d5fb856fe61758086"
    )
    assert not {"user", "password"}.intersection(publisher.get("with", {}))
    assert publisher.get("with", {}).get("attestations", "true") == "true"


def test_prerelease_cannot_replace_stable_documentation():
    flow = workflow("release.yml")
    docs = flow["jobs"]["stable-docs"]
    assert docs["needs"] == ["candidate", "publish"]
    assert "needs.candidate.outputs.publish_stable_docs == 'true'" in docs["if"]
    assert "vars.TOYTREE_DOCS_PUBLISH_ENABLED == 'true'" in docs["if"]
    steps = flow["jobs"]["publish"]["steps"]
    command = next(s["run"] for s in steps if "--prerelease" in s.get("run", ""))
    assert "--prerelease --latest=false" in command
    assert all("python -m build" not in s.get("run", "") for s in steps)
    recheck = next(s for s in steps if "Reject a tag" in s.get("name", ""))
    publisher = next(s for s in steps if s.get("uses", "").startswith("pypa/"))
    assert steps.index(recheck) < steps.index(publisher)
    assert recheck["env"]["RELEASE_COMMIT"] == "${{ needs.candidate.outputs.commit }}"


def test_checks_are_serial_and_use_the_requested_revision():
    flow = workflow("checks.yml")
    jobs = flow["jobs"]
    assert jobs["tests"]["strategy"]["max-parallel"] == "1"
    assert jobs["reference-replay"]["needs"] == "tests"
    assert jobs["bayesian"]["needs"] == "reference-replay"
    assert jobs["docs"]["needs"] == "bayesian"
    assert jobs["distributions"]["needs"] == "docs"
    for job in jobs.values():
        checkout = next(
            s for s in job["steps"] if s.get("uses", "").startswith("actions/checkout@")
        )
        assert checkout["with"]["ref"] == "${{ inputs.ref }}"
    assert workflow("ci.yml")["concurrency"] == workflow("release.yml")["concurrency"]
    assert flow["permissions"] == {"contents": "read"}


def test_exact_replay_requires_recorded_numerical_environment():
    job = workflow("checks.yml")["jobs"]["reference-replay"]
    assert job["runs-on"] == "ubuntu-24.04"
    assert job["env"]["TOYTREE_REQUIRE_FROZEN_REPLAY"] == "1"
    assert job["env"]["OPENBLAS_CORETYPE"] == "Haswell"
    assert "AVX512F" in job["env"]["NPY_DISABLE_CPU_FEATURES"].split(",")
    setup = next(s["run"] for s in job["steps"] if "micromamba" in s.get("run", ""))
    assert (
        "https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2"
        in setup
    )
    # Reject changes to the archive before extracting, and to the binary before use.
    archive_check = setup.index(
        "9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b"
        '  $RUNNER_TEMP/micromamba.tar.bz2" | sha256sum --check'
    )
    extract = setup.index('tar -xOjf "$RUNNER_TEMP/micromamba.tar.bz2" bin/micromamba')
    binary_check = setup.index(
        "701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd"
        '  $RUNNER_TEMP/micromamba" | sha256sum --check'
    )
    assert (
        archive_check
        < extract
        < binary_check
        < setup.index('"$RUNNER_TEMP/micromamba" create')
    )
    assert "--file validation/pcm_inference/conda-replay-linux-64.lock" in setup
    assert '"$RUNNER_TEMP/replay-env/bin" >> "$GITHUB_PATH"' in setup
    lock = (ROOT / "validation/pcm_inference/conda-replay-linux-64.lock").read_text()
    assert "@EXPLICIT" in lock
    packages = [line for line in lock.splitlines() if line.startswith("https://")]
    assert packages
    for line in packages:
        url, digest = line.rsplit("#", 1)
        assert url.startswith("https://conda.anaconda.org/conda-forge/")
        assert len(digest) == 64 and all(c in "0123456789abcdef" for c in digest)
    reference = json.loads(
        (ROOT / "validation/pcm_inference/fixtures/threshold_gibbs_v1.json").read_text()
    )
    for package in ("python", "numpy", "scipy"):
        assert any(f"/{package}-{reference[package]}-" in line for line in packages)
    assert any("/libopenblas-" in line for line in packages)
    assert any("requirements-replay-ci.txt" in s.get("run", "") for s in job["steps"])
    assert any(
        "default_matches_pre_refactor_draws" in s.get("run", "") for s in job["steps"]
    )


def test_docs_deployment_requires_complete_versioned_artifact():
    checks = workflow("checks.yml")["jobs"]["docs"]["steps"]
    commands = "\n".join(step.get("run", "") for step in checks)
    assert "--site-url https://eaton-lab.org/toytree/4.0/" in commands
    assert "versioned_docs.py fetch-legacy" in commands
    assert "versioned_docs.py assemble" in commands
    assert "versioned_docs.py verify site" in commands
    artifact = next(
        s for s in checks if s.get("with", {}).get("name") == "docs-preview"
    )
    assert artifact["with"]["include-hidden-files"] == "true"
    docs_job = workflow("release.yml")["jobs"]["stable-docs"]
    assert docs_job["permissions"]["contents"] == "read"
    steps = docs_job["steps"]
    verify = next(
        i for i, s in enumerate(steps) if "versioned_docs.py verify" in s.get("run", "")
    )
    upload = next(
        i
        for i, s in enumerate(steps)
        if s.get("uses", "").startswith("actions/upload-pages-artifact")
    )
    deploy = next(
        i
        for i, s in enumerate(steps)
        if s.get("uses", "").startswith("actions/deploy-pages")
    )
    assert verify < upload < deploy
    assert all("build_docs.py" not in s.get("run", "") for s in steps)
