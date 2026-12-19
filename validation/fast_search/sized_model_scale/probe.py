"""Prototype fixed preconditioning for the growing shared-model parameter block."""
import numpy as np
from validation.fast_search.model_coordinate_scale.probe import factory


def candidate(fun, x0, *, ngroups, jac, method, bounds, options):
    # Shared model curvature grows with the number of observable branch groups.
    # Keep small problems unchanged; damp the shared block smoothly on larger ones.
    factor = min(1.0, np.sqrt(200.0 / max(1, ngroups)))
    return factory(factor)(fun, x0, ngroups=ngroups, jac=jac, method=method,
                           bounds=bounds, options=options)
