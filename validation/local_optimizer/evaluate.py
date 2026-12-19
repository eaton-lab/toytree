"""Retain SciPy's optimizer while compiling its complete local objective."""

import numpy as np

from validation.local_optimizer.kernel import objective
from validation.local_optimizer.probe import prepare


def evaluate(self, lengths, gradient=True):
    """Prototype callback with the same cache-validity and count contract."""
    self.cache._assert_current()
    self.evaluations += 1
    if not hasattr(self, "_prototype_data"):
        self._prototype_data = prepare(self)
    value, score = objective(lengths, self._prototype_data)
    return (
        -value * self.cache.nsites,
        -score * self.cache.nsites if gradient and np.isfinite(value) else None,
    )
