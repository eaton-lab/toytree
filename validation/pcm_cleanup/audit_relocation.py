"""Compare executable ASTs with the saved pre-cleanup source archive.

Imports, docstrings and removed standalone demonstrations are excluded. This
supplements the numerical regressions; differences remain review items, not
failures automatically waived as refactoring.
"""

import argparse
import ast
import json
import tarfile
from pathlib import Path


class Executable(ast.NodeTransformer):
    """Remove presentation/import differences without normalizing arithmetic."""

    def visit_Import(self, node):
        return None

    def visit_ImportFrom(self, node):
        return None

    def visit_Expr(self, node):
        if isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
            return None
        return self.generic_visit(node)

    def visit_If(self, node):
        if "__name__" in ast.unparse(node.test):
            return None
        return self.generic_visit(node)

    def visit_FunctionDef(self, node):
        if node.name == "_example":
            return None
        return self.generic_visit(node)


def audit(snapshot):
    moves = json.loads(Path("validation/pcm_cleanup/moves.json").read_text())
    equal, different = [], []
    with tarfile.open(snapshot) as tar:
        # Read the compressed archive once rather than seeking for every file.
        original = {m.name: tar.extractfile(m).read() for m in tar if m.name in moves}
    for old, new in moves.items():
        before = ast.dump(Executable().visit(ast.parse(original[old])))
        after = ast.dump(Executable().visit(ast.parse(Path(new).read_text())))
        (equal if before == after else different).append(new)

    split_checks = {}
    reverse = {new: old for old, new in moves.items()}
    splits = json.loads(Path("validation/pcm_cleanup/splits.json").read_text())
    for source, destinations in splits.items():
        before = {
            getattr(n, "name", ""): n for n in ast.parse(original[reverse[source]]).body
        }
        for destination, names in destinations.items():
            after = {
                getattr(n, "name", ""): n
                for n in ast.parse(Path(destination).read_text()).body
            }
            for name in names:
                split_checks[f"{destination}:{name}"] = ast.dump(
                    Executable().visit(before[name])
                ) == ast.dump(Executable().visit(after[name]))
    return {
        "unchanged_executable_ast": equal,
        "reviewed_differences": different,
        "split_definitions_unchanged": split_checks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.snapshot), indent=2))
