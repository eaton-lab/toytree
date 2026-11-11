"""Profile one warmed complete search; timing overhead is not a benchmark."""

import cProfile
import io
import json
import os
import pstats
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
from validation.empirical_search.study import run

BASE = Path(__file__).resolve().parent
run(("woodmouse", "distance", "small"))
profile = cProfile.Profile()
profile.enable()
row = run(("laurasiatherian", "73", "large"))
profile.disable()
stream = io.StringIO()
stats = pstats.Stats(profile, stream=stream)
stats.sort_stats("cumulative").print_stats(60)
(BASE / "profile-search.txt").write_text(stream.getvalue())
(BASE / "profile-result.json").write_text(json.dumps(row, indent=2) + "\n")
print(stream.getvalue())
