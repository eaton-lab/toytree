"""Profile the default audit setting after warming compiled kernels."""

import cProfile
import json
import os
import pstats
from pathlib import Path

from validation.search_audit_cost.worker import run

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"
run(("laurasiatherian", "73", "large"), False)
profile = cProfile.Profile()
profile.enable()
row = run(("laurasiatherian", "73", "large"), False)
profile.disable()
base = Path(__file__).parent
profile.dump_stats(str(base / "search.prof"))
(base / "profile-endpoint.json").write_text(json.dumps(row, indent=2) + "\n")
with (base / "profile.txt").open("w") as output:
    pstats.Stats(profile, stream=output).strip_dirs().sort_stats(
        "cumulative"
    ).print_stats(55)
