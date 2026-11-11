"""Profile the complete stable-transition mammal search after compiler warm-up."""

import cProfile
import json
import os
import pstats
from pathlib import Path


def main():
    """Profile explicitly; importing this module has no backend side effects."""
    for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
        os.environ[key] = "numba"
    os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
    from validation.empirical_search.study import run  # noqa: E402

    base = Path(__file__).parent
    run(("woodmouse", "distance", "small"))
    profile = cProfile.Profile()
    profile.enable()
    row = run(("laurasiatherian", "73", "large"))
    profile.disable()
    profile.dump_stats(str(base / "search.prof"))
    (base / "endpoint.json").write_text(json.dumps(row, indent=2) + "\n")
    with (base / "profile.txt").open("w") as output:
        pstats.Stats(profile, stream=output).strip_dirs().sort_stats(
            "cumulative"
        ).print_stats(65)
    print(row["status"], row["seconds"], row.get("score"), flush=True)


if __name__ == "__main__":
    main()
