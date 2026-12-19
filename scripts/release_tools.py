"""Validate release identities and distributions without publishing anything."""

from __future__ import annotations

import argparse
import ast
import email
import json
import re
import subprocess
import tarfile
import zipfile
from pathlib import Path

from packaging.utils import parse_sdist_filename, parse_wheel_filename
from packaging.version import Version

ROOT = Path(__file__).resolve().parents[1]
RELEASE_TAG = re.compile(r"v?(4\.\d+\.\d+(?:(?:a|b|rc)\d+)?)\Z")


def source_version(root: Path) -> str:
    """Read the single source of version truth without importing the package."""
    for node in ast.parse((root / "toytree/__init__.py").read_text()).body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "__version__" for t in node.targets
        ):
            return ast.literal_eval(node.value)
    raise ValueError("No literal toytree.__version__ found")


def classify_tag(tag: str, version: str) -> dict:
    """Accept canonical 4.x final/alpha/beta/RC tags, never dev/local/post tags."""
    match = RELEASE_TAG.fullmatch(tag)
    if not match or match[1] != str(Version(match[1])):
        raise ValueError("Use a canonical 4.x tag, e.g. 4.0.0a1, v4.0.0b1, or 4.0.0")
    if match[1] != version:
        raise ValueError(
            f"Tag version {match[1]} does not match source version {version}"
        )
    prerelease = Version(version).is_prerelease
    return {
        "tag": tag,
        "version": version,
        "prerelease": prerelease,
        "publish_stable_docs": not prerelease,
    }


def git(root: Path, *args: str) -> str:
    """Perform bounded read-only Git queries."""
    return subprocess.check_output(
        [
            "git",
            "-c",
            "core.preloadIndex=false",
            "-c",
            "index.threads=1",
            "-c",
            "core.fsmonitor=false",
            *args,
        ],
        cwd=root,
        text=True,
    ).strip()


def validate_candidate(root: Path, tag: str) -> dict:
    """Require a real existing tag on exactly the checked-out candidate commit."""
    result = classify_tag(tag, source_version(root))
    sha = git(root, "rev-parse", "HEAD")
    if git(root, "rev-parse", "--verify", f"refs/tags/{tag}^{{commit}}") != sha:
        raise ValueError("The checked-out candidate does not match the requested tag")
    if git(
        root,
        "status",
        "--porcelain",
        "--untracked-files=all",
        "--",
        "toytree",
        "pyproject.toml",
    ):
        raise ValueError("The candidate has modified or untracked package sources")
    return {**result, "commit": sha}


def check_distributions(directory: Path, version: str) -> dict:
    """Check artifact identity, license metadata and text, and package contents."""
    wheels, sdists = sorted(directory.glob("*.whl")), sorted(directory.glob("*.tar.gz"))
    if len(wheels) != 1 or len(sdists) != 1:
        raise ValueError("Expected exactly one wheel and one source distribution")
    for path, parse in (
        (wheels[0], parse_wheel_filename),
        (sdists[0], parse_sdist_filename),
    ):
        name, found, *_ = parse(path.name)
        if name != "toytree" or str(found) != version:
            raise ValueError(f"Wrong distribution identity: {path.name}")
    notice = (ROOT / "LICENSE.txt").read_bytes()
    with zipfile.ZipFile(wheels[0]) as archive:
        names = archive.namelist()
        metadata = [n for n in names if n.endswith(".dist-info/METADATA")]
        if len(metadata) != 1:
            raise ValueError("Wheel has ambiguous package metadata")
        wheel_meta = email.message_from_bytes(archive.read(metadata[0]))
        license_name = metadata[0].removesuffix("METADATA") + "licenses/LICENSE.txt"
        if license_name not in names or archive.read(license_name) != notice:
            raise ValueError("Wheel must include the project's LICENSE.txt")
        for name in names:
            if name.split("/")[0] not in {"toytree", metadata[0].split("/")[0]}:
                raise ValueError(f"Unexpected wheel content: {name}")
    with tarfile.open(sdists[0]) as archive:
        names = [m.name for m in archive.getmembers()]
        roots = {n.split("/")[0] for n in names}
        if len(roots) != 1:
            raise ValueError("Source distribution has multiple roots")
        root = next(iter(roots))
        metadata_name = root + "/PKG-INFO"
        stream = archive.extractfile(metadata_name)
        if stream is None:
            raise ValueError("Source distribution lacks PKG-INFO")
        sdist_meta = email.message_from_bytes(stream.read())
        license_name = root + "/LICENSE.txt"
        license_stream = (
            archive.extractfile(license_name) if license_name in names else None
        )
        if license_stream is None or license_stream.read() != notice:
            raise ValueError(
                "Source distribution must include the project's LICENSE.txt"
            )
        if any(n.split("/")[1:2] in (["site"], ["build"], [".git"]) for n in names):
            raise ValueError(
                "Source distribution includes generated site/build/Git data"
            )
    for artifact, metadata in (
        ("Wheel", wheel_meta),
        ("Source distribution", sdist_meta),
    ):
        # A legacy license classifier can contradict the SPDX expression.
        if (
            metadata.get_all("License-Expression") != ["BSD-3-Clause"]
            or "LICENSE.txt" not in metadata.get_all("License-File", [])
            or metadata["License"] is not None
            or any(
                c.startswith("License ::") for c in metadata.get_all("Classifier", [])
            )
        ):
            raise ValueError(
                f"{artifact} must declare BSD-3-Clause with LICENSE.txt and "
                "omit legacy license fields and classifiers"
            )
        if metadata["Name"].lower() != "toytree" or metadata["Version"] != version:
            raise ValueError(
                "Embedded distribution metadata does not match the candidate"
            )
    return {"version": version, "files": [p.name for p in (*wheels, *sdists)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    candidate = sub.add_parser("candidate")
    candidate.add_argument("--tag", required=True)
    candidate.add_argument("--root", type=Path, default=ROOT)
    candidate.add_argument("--github-output", type=Path)
    distributions = sub.add_parser("distributions")
    distributions.add_argument("directory", type=Path)
    distributions.add_argument("--version", default=source_version(ROOT))
    args = parser.parse_args()
    if args.command == "candidate":
        result = validate_candidate(args.root, args.tag)
        if args.github_output:
            with args.github_output.open("a") as stream:
                for key, value in result.items():
                    formatted = str(value).lower() if isinstance(value, bool) else value
                    stream.write(f"{key}={formatted}\n")
    else:
        result = check_distributions(args.directory, args.version)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
