#!/usr/bin/env python

"""Phylogenetic comparative methods exposed as a lazy-loaded package API.

All PCM source code lives under ``toytree.pcm.src``. Public functions are
exposed here so they can be accessed either from :mod:`toytree.pcm` or from
the ``tree.pcm`` API on :class:`toytree.ToyTree` instances.

Examples
--------
>>> tree = toytree.rtree.unittree(ntips=10, treeheight=100, seed=123)
>>> toytree.pcm.simulate_discrete_trait(tree, nstates=3, model="ER")

>>> tree = toytree.rtree.unittree(ntips=10, treeheight=100, seed=123)
>>> tree.pcm.simulate_discrete_trait(nstates=3, model="ER")
"""

from __future__ import annotations

import importlib

from toytree.pcm._registry import MODULE_EXPORTS as _MODULE_EXPORTS

_LAZY_ATTRS = {
    name: (module_name, name)
    for module_name, names in _MODULE_EXPORTS.items()
    for name in names
}

__all__ = list(_LAZY_ATTRS)


def __getattr__(name: str):
    """Lazily import public PCM functions and result classes on first access."""
    if name not in _LAZY_ATTRS:
        raise AttributeError(name)
    module_name, attr_name = _LAZY_ATTRS[name]
    module = importlib.import_module(module_name)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


def __dir__():
    """Return module attributes plus lazily available public names."""
    return sorted(set(globals()) | set(__all__))
