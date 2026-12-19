"""Compare declared public APIs without importing either ToyTree version.

Run with the docs extra installed. The baseline must be a source export of
3.0.11, not an installed package or a different revision of main. This inventory
finds signature changes; it cannot certify behavioral or numerical compatibility.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "docs"))
import api_reference as api  # noqa: E402
import griffe  # noqa: E402


def verify_baseline(root: Path, git: list[str]) -> str:
    """Verify every historical Python file against the actual Git tag blobs."""
    revision = subprocess.check_output(
        [*git, "rev-parse", "3.0.11^{commit}"], cwd=ROOT, text=True
    ).strip()
    entries = subprocess.check_output(
        [*git, "ls-tree", "-r", "-z", revision, "--", "toytree"], cwd=ROOT
    )
    expected = {}
    for entry in entries.split(b"\0"):
        if entry:
            meta, path = entry.split(b"\t", 1)
            if path.endswith(b".py"):
                expected[path.decode()] = meta.split()[2].decode()
    algorithm = subprocess.check_output(
        [*git, "rev-parse", "--show-object-format"], cwd=ROOT, text=True
    ).strip()
    actual = {}
    for path in (root / "toytree").rglob("*.py"):
        content = path.read_bytes()
        blob = f"blob {len(content)}\0".encode() + content
        actual[path.relative_to(root).as_posix()] = hashlib.new(
            algorithm, blob
        ).hexdigest()
    if actual != expected:
        raise ValueError("Baseline Python sources differ from the 3.0.11 Git tag")
    return revision


def inventory(root: Path, modules: list[str]) -> dict:
    """Inventory public exports, their class members and decorated bound forms."""
    api.literal_assignments.cache_clear()
    loader = griffe.GriffeLoader(search_paths=[root], allow_inspection=False)
    # Otherwise Griffe tries ./toytree before its explicit search paths, which
    # would silently audit the working checkout in place of the old release.
    package = loader.load("toytree", try_relative_path=False)
    if package.filepath.resolve() != (root / "toytree/__init__.py").resolve():
        raise ValueError("API extraction resolved outside the requested source tree")
    records, unresolved = {}, {}

    def add(name, target, bound=False):
        try:
            obj = loader.modules_collection[target]
            obj = obj.final_target if obj.is_alias else obj
        except (KeyError, griffe.AliasResolutionError) as exc:
            unresolved[name] = str(exc)
            return
        if obj.is_module or not obj.path.startswith("toytree."):
            return
        params = list(getattr(obj, "parameters", []))
        if obj.is_class and "__init__" in obj.members:
            params = list(obj.members["__init__"].parameters)
        if params and (bound or obj.is_class):
            params = params[1:]
        records[name] = {
            "kind": obj.kind.value,
            "parameters": [
                {
                    "name": p.name,
                    "kind": p.kind.value,
                    "default": str(p.default) if p.default is not None else None,
                }
                for p in params
            ],
            "target": obj.path,
            "source": str(obj.filepath.relative_to(root)),
            "line": obj.lineno,
        }
        # Bound forms are real user-facing spellings, not private source paths.
        if not bound:
            for alias in api.bound_names(obj):
                add(alias, obj.path, bound=True)
        if obj.is_class:
            for member_name, member in sorted(obj.members.items()):
                if member_name.startswith("_"):
                    continue
                if member.is_function or member.is_attribute:
                    add(
                        f"{name}.{member_name}",
                        member.path,
                        bound=member.is_function
                        and "staticmethod" not in member.labels,
                    )

    for module in modules:
        if not api.module_file(root, module).exists():
            continue
        exports, tree_only = api.lazy_exports(root, module)
        if not exports:
            obj = loader.modules_collection[module]
            for name in sorted(obj.exports if obj.exports is not None else obj.members):
                if name.startswith("_"):
                    continue
                if name not in obj.members:
                    unresolved[f"{module}.{name}"] = (
                        "Declared in __all__ but absent from module"
                    )
                    continue
                member = obj.members[name]
                if member.is_alias and not member.target_path.startswith("toytree."):
                    continue
                exports[name] = member.path
        for name, target in sorted(exports.items()):
            add(f"{module}.{name}", target)
        for name, target in sorted(tree_only.items()):
            obj = loader.modules_collection[target]
            for alias in api.bound_names(obj):
                add(alias, target, bound=True)
    return {"objects": records, "unresolved": unresolved}


def compare(before: dict, after: dict) -> dict:
    """Report removals and all parameter changes, leaving semantics for review."""
    old, new = before["objects"], after["objects"]
    changes = []
    for name in sorted(old.keys() & new.keys()):
        a, b = old[name], new[name]
        if a["kind"] != b["kind"] or a["parameters"] != b["parameters"]:
            changes.append({"name": name, "before": a, "after": b})
    return {
        "removed": {k: old[k] for k in sorted(old.keys() - new.keys())},
        "added": sorted(new.keys() - old.keys()),
        "signature_changes": changes,
        "baseline_unresolved": before["unresolved"],
        "candidate_unresolved": after["unresolved"],
        "counts": {
            "baseline_objects": len(old),
            "candidate_objects": len(new),
            "removed": len(old.keys() - new.keys()),
            "added": len(new.keys() - old.keys()),
            "signature_changes": len(changes),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("--candidate", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    baseline, candidate = args.baseline.resolve(), args.candidate.resolve()
    if (
        api.literal_assignments(baseline / "toytree/__init__.py")["__version__"]
        != "3.0.11"
    ):
        parser.error("baseline must identify itself as 3.0.11")
    sections = json.loads((ROOT / "docs/api_sections.json").read_text())["sections"]
    modules = sorted({s["module"] for s in sections} | {"toytree.style"})
    git = [
        "git",
        "-c",
        "core.preloadIndex=false",
        "-c",
        "index.threads=1",
        "-c",
        "core.fsmonitor=false",
    ]
    revision = verify_baseline(baseline, git)
    report = compare(inventory(baseline, modules), inventory(candidate, modules))
    report["baseline_revision"] = revision
    report["candidate"] = api.provenance(candidate)
    report["tool_versions"] = {"python": sys.version.split()[0]}
    for name in ("griffe", "griffelib"):
        try:
            report["tool_versions"][name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            pass
    report["source_hashes"] = {}
    for label, root in (("baseline", baseline), ("candidate", candidate)):
        digest = hashlib.sha256()
        for path in sorted((root / "toytree").rglob("*.py")):
            digest.update(path.relative_to(root).as_posix().encode() + b"\0")
            digest.update(path.read_bytes() + b"\0")
        report["source_hashes"][label] = digest.hexdigest()
    report["scope"] = (
        "Static exported names, public class members and decorator-bound methods; "
        "annotations, implementation-path changes, numerical results, CLI grammar "
        "and persistence behavior require the accompanying manual audit. "
        "New optional arguments are reported alongside incompatible changes."
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report["counts"], indent=2))
    if report["candidate_unresolved"]:
        raise SystemExit("Candidate has unresolved public exports; inspect the report")


if __name__ == "__main__":
    main()
