"""Record versions, single-thread controls, and hashes of measured code."""

import hashlib
import json
import os
import platform
from pathlib import Path

import numba
import numpy
import scipy

paths = list(Path("toytree/infer/src").glob("*.py"))
record = {
    "python": platform.python_version(),
    "platform": platform.platform(),
    "numpy": numpy.__version__,
    "scipy": scipy.__version__,
    "numba": numba.__version__,
    "threads": {
        key: os.environ.get(key)
        for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]
    },
    "load_average": os.getloadavg(),
    "sha256": {
        str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths
    },
}
Path(__file__).with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
