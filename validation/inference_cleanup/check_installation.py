"""Verify an isolated wheel installation, optionally blocking Numba imports."""

import importlib.abc
import json
import sys
import warnings
from pathlib import Path

blocked = "--without-acceleration" in sys.argv


class BlockNumba(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "numba" or fullname.startswith("numba."):
            raise ModuleNotFoundError(
                "Optional acceleration disabled by installation check"
            )


if blocked:
    sys.meta_path.insert(0, BlockNumba())
import toytree

assert (
    Path(toytree.__file__).resolve().is_relative_to(Path(sys.argv[1]).resolve())
), toytree.__file__
assert "numba" not in sys.modules
assert not hasattr(toytree.infer, "consistency_and_retention_indices")
alignment = toytree.tree("((a:.1,b:.2):.1,c:.1,d:.2);").pcm.simulate_sequence_alignment(
    50, model=toytree.infer.NucleotideModel("JC69"), seed=4, return_type="alignment"
)
distance = toytree.infer.infer_distance_tree(alignment, full=True)
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    result = toytree.infer.infer_likelihood_tree(
        alignment, search_kwargs={"search_mode": "fast"}, full=True
    )
configuration = result["search"]["search_configuration"]
assert configuration["effective_mode"] == (
    "standard" if blocked else "fast"
), configuration
assert result["summary"]["verified_fit"]
print(
    json.dumps(
        {
            "installed_path": toytree.__file__,
            "acceleration_blocked": blocked,
            "configuration": configuration,
            "log_likelihood": result["summary"]["log_likelihood"],
        }
    )
)
