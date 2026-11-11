"""Attribute reference work without treating profiled elapsed time as a benchmark."""

import cProfile
import json
import os
import pstats
from pathlib import Path

from validation.empirical_search.study import run

base = Path(__file__).resolve().parent / "results"
for dataset, start in (("woodmouse", "distance"), ("laurasiatherian", "73")):
    profile = cProfile.Profile()
    load = os.getloadavg()
    profile.enable()
    row = run((dataset, start, "small" if dataset == "woodmouse" else "large"))
    profile.disable()
    stats = pstats.Stats(profile)
    functions = []
    for (filename, line, name), (
        primitive,
        total,
        own,
        cumulative,
        callers,
    ) in stats.stats.items():
        if name in (
            "_evaluate_category",
            "evaluate",
            "adaptive_derivative",
            "transition_matrix",
            "_normalized",
            "_normalize",
            "minimize",
            "fit_sequence_tree",
            "joint_fit",
        ):
            functions.append(
                dict(
                    file=filename,
                    line=line,
                    name=name,
                    calls=total,
                    own_seconds=own,
                    cumulative_seconds=cumulative,
                )
            )
    (base / f"profile-{dataset}.json").write_text(
        json.dumps(dict(result=row, load=load, functions=functions), indent=2)
    )
