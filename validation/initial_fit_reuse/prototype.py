"""Experimental initial-fit reuse: timing probe, not a production API."""

import copy
from contextlib import contextmanager

from toytree.infer.src.search import sequence_joint_search as joint
from toytree.infer.src.search import sequence_search as search


@contextmanager
def reuse_initial():
    """Replace the initial fixed-model refit with its verified joint input."""
    original_joint = joint.fit_sequence_tree
    original_search = joint.search_sequence_tree
    original_fit = search.fit_sequence_tree
    latest = None

    def fit(*args, **kwargs):
        nonlocal latest
        latest = original_joint(*args, **kwargs)
        return latest

    def scan(tree, *args, **kwargs):
        first = True

        def branch(candidate, *args, **kwargs):
            nonlocal first
            if first and latest is not None and tree is latest["tree"]:
                first = False
                assert latest["solver"]["verification"]["passed"]
                result = copy.deepcopy(latest)
                result["tree"] = candidate.copy()
                return result
            first = False
            return original_fit(candidate, *args, **kwargs)

        search.fit_sequence_tree = branch
        try:
            return original_search(tree, *args, **kwargs)
        finally:
            search.fit_sequence_tree = original_fit

    joint.fit_sequence_tree = fit
    joint.search_sequence_tree = scan
    try:
        yield
    finally:
        joint.fit_sequence_tree = original_joint
        joint.search_sequence_tree = original_search
        search.fit_sequence_tree = original_fit
