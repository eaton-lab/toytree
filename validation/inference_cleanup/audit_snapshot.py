"""Audit public signatures, frozen sources and a cleanup-only file manifest.

Run from the repository root with the pre-cleanup archive path.
"""

import argparse
import ast
import json
import subprocess
import tarfile
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("archive", type=Path)
parser.add_argument("--manifest", type=Path)
parser.add_argument("--index-patch", type=Path)
args = parser.parse_args()
repo = Path.cwd()
changes = []
frozen = []
with tarfile.open(args.archive) as archive:
    members = {m.name: m for m in archive.getmembers() if m.isfile()}
    for name, m in members.items():
        path = repo / name
        original = archive.extractfile(m).read()
        if not path.exists():
            changes.append({"path": name, "change": "deleted"})
        elif original != path.read_bytes():
            changes.append({"path": name, "change": "modified"})
        if name.startswith("validation/") and (
            ("/source-snapshots/" in name or "/reference/" in name)
            or path.name.startswith("reference")
            or path.stem.endswith("_before")
            or path.name == "initial_optimized_sequence_tree.py"
        ):
            assert path.read_bytes() == original, name
            frozen.append(name)
    files = (
        subprocess.check_output(
            ["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z"]
        )
        .decode()
        .split("\0")
    )
    for name in files:
        if name and name not in members and Path(name).is_file():
            changes.append({"path": name, "change": "added"})
    names = sum(
        json.loads(
            Path("validation/inference_release/public_api.json").read_text()
        ).values(),
        [],
    )

    def signatures(s):
        try:
            parsed = ast.parse(s)
        except SyntaxError:
            return {}
        result = {}
        for node in parsed.body:
            if isinstance(node, ast.FunctionDef) and node.name in names:
                result[node.name] = ast.dump(node.args)
            elif isinstance(node, ast.ClassDef) and node.name in names:
                init = next(
                    (
                        n
                        for n in node.body
                        if isinstance(n, ast.FunctionDef) and n.name == "__init__"
                    ),
                    None,
                )
                if init:
                    result[node.name] = ast.dump(init.args)
        return result

    before = {}
    after = {}
    for name, m in members.items():
        if name.startswith("toytree/infer/") and name.endswith(".py"):
            before.update(signatures(archive.extractfile(m).read()))
    for path in Path("toytree/infer").rglob("*.py"):
        after.update(signatures(path.read_bytes()))
    assert before == after, (
        before.keys() ^ after.keys(),
        [n for n in before if before[n] != after.get(n)],
    )
    print("Public constructor/function signatures unchanged:", len(after))
print("Frozen validation files unchanged:", len(frozen))
changes.sort(key=lambda x: x["path"])
if args.manifest:
    args.manifest.write_text(json.dumps(changes, indent=2) + "\n")
for prefix in ["toytree/infer/", "toytree/", "tests/", "validation/", "docs/"]:
    subset = [
        x
        for x in changes
        if x["path"].startswith(prefix)
        and (prefix != "toytree/" or not x["path"].startswith("toytree/infer/"))
    ]
    print(prefix, len(subset))
    if prefix == "toytree/":
        print("\n".join(x["path"] for x in subset))
if args.index_patch:
    assert (
        subprocess.check_output(["git", "diff", "--cached", "--binary"])
        == args.index_patch.read_bytes()
    )
    print("Git index unchanged")
