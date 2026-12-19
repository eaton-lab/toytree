"""Load historical inference source without editing its archived bytes."""

import ast
import importlib.util
import json
from pathlib import Path

_MODULES = json.loads(Path(__file__).with_name("module-map.json").read_text())


class CurrentImports(ast.NodeTransformer):
    """Translate only imports from the former flat private module layout."""

    def __init__(self, package=None):
        self.package = package

    def visit_ImportFrom(self, node):
        module = node.module or ""
        old = module.removeprefix("toytree.infer.src.")
        if (
            node.level == 1 or module.startswith("toytree.infer.src.")
        ) and old in _MODULES:
            node.module = "toytree.infer.src." + _MODULES[old]
            node.level = 0
            return node
        if node.level and self.package:
            module = importlib.util.resolve_name(
                "." * node.level + module, self.package
            )
        if module.startswith("validation.") and module.rsplit(".", 1)[-1].startswith(
            "reference"
        ):
            # Some frozen kernels import other frozen kernels. Adapt that
            # dependency too, without modifying either archived source file.
            statements = []
            for alias in node.names:
                if alias.name == "*":
                    raise ImportError("Snapshot adapter requires explicit imports.")
                statement = ast.parse(
                    f"{alias.asname or alias.name} = "
                    "__import__('validation.inference_cleanup.import_snapshot', "
                    f"fromlist=['load_snapshot']).load_snapshot({module!r}).{alias.name}"
                ).body[0]
                ast.increment_lineno(statement, node.lineno - 1)
                statements.append(ast.copy_location(statement, node))
            return statements
        return node


def exec_snapshot(spec, module):
    """Execute a source snapshot with current private import destinations."""
    source = Path(spec.origin).read_text()
    tree = CurrentImports(module.__package__).visit(
        ast.parse(source, filename=spec.origin)
    )
    exec(compile(tree, spec.origin, "exec"), module.__dict__)


def load_snapshot(name):
    """Load an archived validation module through the import-only adapter."""
    import importlib.util
    import sys

    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.find_spec(name)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        tree = CurrentImports(module.__package__).visit(
            ast.parse(Path(spec.origin).read_text(), filename=spec.origin)
        )
        exec(compile(tree, spec.origin, "exec"), module.__dict__)
    except BaseException:
        del sys.modules[name]
        raise
    return module
