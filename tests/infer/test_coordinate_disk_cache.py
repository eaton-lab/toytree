"""The shared compiled optimizer must remain reusable across fresh processes."""

import json
import os
import subprocess
import sys

import pytest


@pytest.mark.parametrize("module", ["_sequence_coordinate_numba", "_sequence_mixture_coordinate_numba"])
def test_coordinate_optimizer_disk_cache(tmp_path, module):
    """Passing the point kernel must not introduce uncacheable function pointers."""
    pytest.importorskip("numba")
    script = r'''
import importlib
import json
import numpy as np
import toytree
from toytree.infer.src.likelihood._sequence_coordinate_numba import prepare_edge
kernel = importlib.import_module("toytree.infer.src.likelihood." + MODULE)
model = toytree.infer.NucleotideModel()
left = np.ones((2, 2, 4))
right = np.ones_like(left)
left[:, :, 0] = .2
right[:, :, 1] = .3
coeff, scales = prepare_edge(left, right, np.zeros((2, 2)), np.zeros((2, 2)),
                             np.sqrt(model._pi), model._eigenvectors)
data = (coeff, scales, left, right, np.array([.5, 1.5]), np.array([.5, .5]),
        model._eigenvalues, model._eigenvectors, model._pi, model._q,
        model._q @ model._q, np.array([1., 2.]), np.array([False, False]), 3)
result = kernel.optimize_scored(.1, 10., data)
assert np.isfinite(result).all()
print(json.dumps({"hits": sum(kernel.optimize_scored._cache_hits.values()),
                  "result": list(result)}))
'''.replace("MODULE", repr(module))
    env = {**os.environ, "NUMBA_CACHE_DIR": str(tmp_path / "cache"),
           "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    first = subprocess.run([sys.executable, "-c", script], env=env, check=True,
                           capture_output=True, text=True, timeout=120)
    second = subprocess.run([sys.executable, "-c", script], env=env, check=True,
                            capture_output=True, text=True, timeout=120)
    assert "Cannot cache" not in first.stderr + second.stderr
    a, b = json.loads(first.stdout), json.loads(second.stdout)
    assert a["hits"] == 0
    assert b["hits"] > 0
    assert a["result"] == b["result"]
