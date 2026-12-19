"""Generate an explicit four-state reverse kernel without changing operation order."""

import ast
import copy
from pathlib import Path


class Substitute(ast.NodeTransformer):
    """Replace the unrolled loop variable with its literal value."""

    def __init__(self, name, value):
        self.name, self.value = name, value

    def visit_Name(self, node):
        """Only substitute the selected four-state loop variable."""
        return ast.Constant(self.value) if node.id == self.name else node


class Unroll(ast.NodeTransformer):
    """Expand fixed four-state loops, preserving their exact order."""

    def visit_For(self, node):
        """Leave all topology and site loops intact."""
        node = self.generic_visit(node)
        if (
            isinstance(node.iter, ast.Call)
            and isinstance(node.iter.func, ast.Name)
            and node.iter.func.id == "range"
            and len(node.iter.args) == 1
            and isinstance(node.iter.args[0], ast.Constant)
            and node.iter.args[0].value == 4
        ):
            return [
                Substitute(node.target.id, value).visit(copy.deepcopy(stmt))
                for value in range(4)
                for stmt in node.body
            ]
        return node


base = Path(__file__).parent
module = ast.parse((base / "reference.py").read_text())
for idx, node in enumerate(module.body):
    if isinstance(node, ast.FunctionDef) and node.name == "reverse":
        module.body[idx] = Unroll().visit(node)
ast.fix_missing_locations(module)
(base / "candidate.py").write_text(ast.unparse(module) + "\n")
