#!/usr/bin/env python

"""Set, retrieve, label, and map tree features with validated metadata."""

from __future__ import annotations

import importlib

__all__ = [
    "get_node_data",
    "get_tip_data",
    "set_node_data",
    "load_data",
    "set_node_data_from_dataframe",
    "relabel",
    "expand_node_mapping",
    "get_color_mapped_feature",
    "get_color_mapped_values",
    "get_range_mapped_feature",
    "get_range_mapped_values",
]

_LAZY_ATTRS = {
    "load_data": ("toytree.data._src.load_data", "load_data"),
    "set_node_data_from_dataframe": ("toytree.data._src.set_node_data", "set_node_data_from_dataframe"),
    "get_node_data": ("toytree.data._src.get_node_data", "get_node_data"),
    "get_tip_data": ("toytree.data._src.get_node_data", "get_tip_data"),
    "set_node_data": ("toytree.data._src.set_node_data", "set_node_data"),
    "relabel": ("toytree.data._src.relabel", "relabel"),
    "expand_node_mapping": (
        "toytree.data._src.expand_node_mapping",
        "expand_node_mapping",
    ),
    "get_color_mapped_feature": (
        "toytree.data._src.map_colors",
        "get_color_mapped_feature",
    ),
    "get_color_mapped_values": (
        "toytree.data._src.map_colors",
        "get_color_mapped_values",
    ),
    "get_range_mapped_feature": (
        "toytree.data._src.map_values",
        "get_range_mapped_feature",
    ),
    "get_range_mapped_values": (
        "toytree.data._src.map_values",
        "get_range_mapped_values",
    ),
}


def __getattr__(name: str):
    """Lazily import data helpers on first access."""
    if name not in _LAZY_ATTRS:
        raise AttributeError(name)
    module_name, attr_name = _LAZY_ATTRS[name]
    module = importlib.import_module(module_name)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


def __dir__():
    """Return module attributes plus lazily available public names."""
    return sorted(set(globals()) | set(__all__) | set(_LAZY_ATTRS))
