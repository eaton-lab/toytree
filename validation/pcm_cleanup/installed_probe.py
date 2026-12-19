"""Exercise an installed wheel outside the checkout, with optional checkpoint replay."""

import argparse
import importlib.abc
import json
import shutil
import sys
import tempfile
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("installed", type=Path)
parser.add_argument("--fixtures", type=Path)
args = parser.parse_args()


class NoBackend(importlib.abc.MetaPathFinder):
    """Make unwanted optional imports fail immediately."""

    def find_spec(self, fullname, path=None, target=None):
        if fullname.split(".")[0] in ("pyro", "torch"):
            raise AssertionError("Unexpected optional import: " + fullname)


if args.fixtures is None:
    sys.meta_path.insert(0, NoBackend())
import numpy as np
import pandas as pd

import toytree

assert Path(toytree.__file__).resolve().is_relative_to(args.installed.resolve())
for name in toytree.pcm.__all__:
    getattr(toytree.pcm, name)
for old in ("traits", "sim", "phylolinalg", "phylocom"):
    assert not (Path(toytree.__file__).parent / "pcm/src" / old).exists()
tree = toytree.rtree.unittree(8, seed=31)
y = tree.pcm.simulate_continuous_trait(seed=57, tips_only=True)
assert tree.pcm.fit_continuous_ml(y, model="BM").converged
frame = pd.DataFrame(
    {"x": np.arange(8), "y": y.to_numpy()}, index=tree.get_tip_labels()
)
assert tree.pcm.pgls("y ~ x", data=frame, lambda_=0.5).converged
np.testing.assert_array_equal(
    toytree.pcm.get_equal_splits(toytree.tree("((a:1,b:1):1,c:2);")), [1.5, 1.5, 2]
)
if args.fixtures:
    with tempfile.TemporaryDirectory() as directory:
        for shape in ("linear", "step", "sigmoid"):
            path = Path(directory) / f"{shape}.pkl"
            shutil.copyfile(args.fixtures / path.name, path)
            fit = toytree.pcm.resume_pgls_nonlinear(path, num_samples=4)
            assert fit.complete
            with np.load(args.fixtures / f"{shape}.npz") as expected:
                for key in expected.files:
                    np.testing.assert_array_equal(fit.draws[key], expected[key])
print(
    json.dumps(
        {
            "installed_module": toytree.__file__,
            "exports": len(toytree.pcm.__all__),
            "optional_backends_blocked": args.fixtures is None,
            "legacy_shapes_replayed": 3 if args.fixtures else 0,
        }
    )
)
