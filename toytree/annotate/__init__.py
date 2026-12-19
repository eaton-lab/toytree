#!/usr/bin/env python

"""Annotate existing ToyTree drawings with data, labels, and scales.

Use ``tree.annotate.add_tip_markers(axes, ...)`` or the equivalent
``toytree.annotate.add_tip_markers(tree, axes, ...)``. Tree-bound methods
select the latest drawing of that tree on the supplied Cartesian axes.

Feature modules load on first access. Experimental image-placement tools
are isolated from this public API and its optional dependencies.
"""

from __future__ import annotations

import importlib

_LAZY_SUBMODULES = {
    "src": "toytree.annotate.src",
}

_MODULE_EXPORTS = {
    "toytree.annotate.src.add_legend": [
        "add_legend",
        "add_legend_from_annotation_marker",
    ],
    "toytree.annotate.src.add_color_scale": [
        "add_color_scale",
        "add_color_scale_from_annotation_marker",
    ],
    "toytree.annotate.src.add_axes_box_outline": [
        "add_axes_box_outline",
        "set_axes_ticks_external",
    ],
    "toytree.annotate.src.add_edge_markers": [
        "add_edge_markers",
        "add_edge_labels",
    ],
    "toytree.annotate.src.add_edge_stochastic_map": [
        "add_edge_stochastic_map",
    ],
    "toytree.annotate.src.add_edges": [
        "add_edges",
    ],
    "toytree.annotate.src.add_node_markers": [
        "add_node_markers",
        "add_node_labels",
        "add_node_bars",
    ],
    "toytree.annotate.src.add_pie_markers": [
        "add_node_pie_markers",
        "add_edge_pie_markers",
    ],
    "toytree.annotate.src.add_scale_bar": [
        "add_axes_scale_bar_to_tree",
        "add_axes_scale_bar_to_mark",
    ],
    "toytree.annotate.src.add_tip_bars": [
        "add_tip_bars",
    ],
    "toytree.annotate.src.add_tip_markers": [
        "add_tip_markers",
    ],
    "toytree.annotate.src.add_tip_paths": [
        "add_tip_paths",
    ],
    "toytree.annotate.src.add_tip_text": [
        "add_tip_text",
    ],
    "toytree.annotate.src.add_tip_tiles": [
        "add_tip_tiles",
    ],
    "toytree.annotate.src._shared.checks": [
        "get_toytree_scale_cartesian",
    ],
}

_PACKAGE_ATTRS = {
    name: (module_name, name)
    for module_name, names in _MODULE_EXPORTS.items()
    for name in names
    if name != "set_axes_ticks_external"
}

_TREE_API_ONLY_ATTRS = {
    "set_axes_ticks_external": (
        "toytree.annotate.src.add_axes_box_outline",
        "set_axes_ticks_external",
    ),
}

__all__ = sorted(_PACKAGE_ATTRS)


def __getattr__(name: str):
    """Lazily import annotate functions and helper submodules on demand."""
    if name in _LAZY_SUBMODULES:
        module = importlib.import_module(_LAZY_SUBMODULES[name])
        globals()[name] = module
        return module

    if name in _PACKAGE_ATTRS:
        module_name, attr_name = _PACKAGE_ATTRS[name]
    elif name in _TREE_API_ONLY_ATTRS:
        module_name, attr_name = _TREE_API_ONLY_ATTRS[name]
    else:
        raise AttributeError(name)

    module = importlib.import_module(module_name)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


def __dir__():
    """Return module attributes plus lazily available public names."""
    return sorted(set(globals()) | set(__all__) | set(_LAZY_SUBMODULES))
