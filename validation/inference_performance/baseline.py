"""Load frozen pre-optimization implementations for tests and measurements."""

import ast
import importlib.util
from pathlib import Path

import pandas as pd

from validation.inference_cleanup.import_snapshot import CurrentImports


class _CurrentImports(CurrentImports):
    """Bind renamed imports without changing the archived reference algorithms."""

    def visit_ImportFrom(self, node):
        """Keep historical local names inside the private baseline namespace."""
        node = super().visit_ImportFrom(node)
        renamed = {
            "neighbor_joining_tree": "matrix_to_nj",
            "bionj_tree": "matrix_to_bionj",
            "bootstrap_sequence_tree": "bootstrap_distance_tree",
        }
        for alias in node.names:
            if alias.name in renamed:
                alias.asname = alias.asname or alias.name
                alias.name = renamed[alias.name]
        return node


def load():
    """Resolve relative imports and bind the captured baseline components."""
    modules = {}
    for name in [
        "_distance_inference",
        "upgma",
        "sequence_distance",
        "sequence_likelihood",
        "distance_diagnostics",
        "distance_fit",
        "sequence_bootstrap",
        "sequence_workflow",
    ]:
        path = Path(__file__).parent / "reference" / (name + ".py")
        spec = importlib.util.spec_from_file_location(
            "toytree.infer.src._baseline_" + name, path
        )
        module = importlib.util.module_from_spec(spec)
        source = _CurrentImports().visit(
            ast.parse(path.read_text(), filename=str(path))
        )
        exec(compile(source, str(path), "exec"), module.__dict__)
        modules[name] = module
    old = modules["_distance_inference"]

    def owned_frame(data):
        # Restore the historical copy contract at the reference boundary.
        # With pandas 2.2 and NumPy 2.4, the archived np.array(frame, copy=True)
        # can alias the caller's frame. Keep archived bytes and arithmetic
        # unchanged, but prevent joining from altering a later stage's input.
        return data.copy(deep=True) if isinstance(data, pd.DataFrame) else data

    def nj(data, negative_edges="allow"):
        return old.joining(owned_frame(data), negative_edges)

    def bionj(data, negative_edges="allow"):
        return old.joining(owned_frame(data), negative_edges, True)

    modules["distance_fit"].distance_tree_diagnostics = modules[
        "distance_diagnostics"
    ].distance_tree_diagnostics
    boot = modules["sequence_bootstrap"]
    boot.neighbor_joining_tree, boot.bionj_tree = nj, bionj
    boot.sequence_distance_matrix = modules[
        "sequence_distance"
    ].sequence_distance_matrix
    boot.sequence_distance_matrix_ml = modules[
        "sequence_likelihood"
    ].sequence_distance_matrix_ml
    workflow = modules["sequence_workflow"]
    workflow.sequence_distance_matrix = boot.sequence_distance_matrix
    workflow.sequence_distance_matrix_ml = boot.sequence_distance_matrix_ml
    workflow.neighbor_joining_tree, workflow.bionj_tree = nj, bionj
    workflow.fit_distance_tree = modules["distance_fit"].fit_distance_tree
    workflow.distance_tree_diagnostics = modules[
        "distance_diagnostics"
    ].distance_tree_diagnostics
    workflow.bootstrap_sequence_tree = boot.bootstrap_sequence_tree
    return dict(
        workflow=workflow.infer_sequence_tree,
        nj=nj,
        bionj=bionj,
        upgma=modules["upgma"].upgma_tree,
        distance=boot.sequence_distance_matrix,
        ml=boot.sequence_distance_matrix_ml,
        bootstrap=boot.bootstrap_sequence_tree,
        fit=modules["distance_fit"].fit_distance_tree,
        diagnostics=modules["distance_diagnostics"].distance_tree_diagnostics,
        encoding=modules["sequence_distance"]._alignment,
    )
