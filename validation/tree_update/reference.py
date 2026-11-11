"""Process-local frozen reference implementations for differential checks."""

import importlib
import json
from contextlib import contextmanager
from pathlib import Path

import toytree
from toytree.mod._src.root_unroot import Rooter


def functions():
    """Load the pre-change methods with their original module globals."""
    result = {}
    for key, entry in json.loads(
        Path(__file__).with_name("reference.json").read_text()
    ).items():
        env = dict(vars(importlib.import_module(entry["module"])))
        exec(entry["source"], env)
        result[key] = env[entry["name"]]
    return result


@contextmanager
def baseline():
    """Temporarily restore all changed dependencies of the reference prune."""
    funcs = functions()
    entries = [
        (toytree.ToyTree, "_update", "update"),
        (toytree.ToyTree, "_iter_nodes_by_name_match", "names"),
        (toytree.ToyTree, "get_nodes", "nodes"),
        (toytree.Node, "_delete", "delete"),
        (toytree.Node, "_detach", "detach"),
        (Rooter, "_insert_root_node", "insert_root"),
    ]
    saved = [(cls, name, getattr(cls, name)) for cls, name, key in entries]
    try:
        for cls, name, key in entries:
            setattr(cls, name, funcs[key])
        yield funcs
    finally:
        for cls, name, value in saved:
            setattr(cls, name, value)
