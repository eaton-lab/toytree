#!/usr/bin/env python

"""Core subpackage for tree and node objects.

The core subpackage contains modules for manipulating and drawing
ToyTree and MultiTree objects.

Examples
--------
>>> import toytree

Parse tree data to a ToyTree instance:
>>> tree = toytree.tree("((a,b),c);")
>>> tree = toytree.tree("https://eaton-lab.org/data/Cyathophora.tre")

Generate random ToyTrees
>>> tree = toytree.rtree.unittree(ntips=10)
>>> tree = toytree.rtree.birth_death_conditioned_tree(ntips=10, crown_age=1.0, birth_rate=0.5, death_rate=0.1)

Generate a MultiTree object
>>> trees = [toytree.rtree.unittree(10) for i in range(5)]
>>> mtree = toytree.mtree(trees)
"""

from __future__ import annotations

import importlib

__all__ = ["Alignment", "ToyTree", "Node", "TreeStyle", "SubStyle", "get_base_tree_style_by_name"]

_LAZY_ATTRS = {
    "Alignment": ("toytree.core.alignment", "Alignment"),
    "ToyTree": ("toytree.core.tree", "ToyTree"),
    "Node": ("toytree.core.node", "Node"),
    "TreeStyle": ("toytree.core.style_base", "TreeStyle"),
    "SubStyle": ("toytree.core.style_base", "SubStyle"),
    "get_base_tree_style_by_name": (
        "toytree.core.style_types",
        "get_base_tree_style_by_name",
    ),
}


def __getattr__(name: str):
    """Lazily import core objects to avoid eager drawing/color imports."""
    if name not in _LAZY_ATTRS:
        raise AttributeError(name)
    module_name, attr_name = _LAZY_ATTRS[name]
    module = importlib.import_module(module_name)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


# easier acces to the main toyplot types
# from toyplot.canvas import Canvas
# from toyplot.coordinates import Cartesian
# from toyplot.mark import Mark
