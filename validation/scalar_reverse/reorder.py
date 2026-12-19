"""Move the site loop outside sibling work without changing per-edge reductions."""

import ast
from pathlib import Path


class SiteWork(ast.NodeTransformer):
    """Select one site's scratch buffers instead of touching the whole matrix."""

    def visit_For(self, node):
        """Inline the existing site iteration body into the new outer loop."""
        node = self.generic_visit(node)
        return (
            node.body
            if isinstance(node.target, ast.Name) and node.target.id == "site"
            else node
        )

    def visit_Subscript(self, node):
        """Limit whole-array scratch initializations to the current site."""
        if isinstance(node.value, ast.Name):
            if node.value.id == "prefix" and isinstance(node.slice, ast.Tuple):
                if isinstance(node.slice.elts[1], ast.Slice):
                    node.slice.elts[1] = ast.Name("site", ast.Load())
            if node.value.id == "suffix" and isinstance(node.slice, ast.Slice):
                node.slice = ast.Tuple(
                    [ast.Name("site", ast.Load()), ast.Slice()], ast.Load()
                )
        return node


base = Path(__file__).parent
module = ast.parse((base / "reference.py").read_text())
reverse = next(
    n for n in module.body if isinstance(n, ast.FunctionDef) and n.name == "reverse"
)
parent = next(
    n for n in reverse.body if isinstance(n, ast.For) and n.target.id == "parent"
)
block = ast.Module(parent.body[2:], type_ignores=[])
block = SiteWork().visit(block)
parent.body = parent.body[:2] + [
    ast.For(
        ast.Name("site", ast.Store()),
        ast.Call(ast.Name("range", ast.Load()), [ast.Name("m", ast.Load())], []),
        block.body,
        [],
    )
]
ast.fix_missing_locations(module)
(base / "candidate.py").write_text(ast.unparse(module) + "\n")
