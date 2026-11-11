"""Profile one current joint fit separately from uninstrumented timings."""

import cProfile
import json
import pstats
from pathlib import Path

from benchmark import run

profiler = cProfile.Profile()
result = profiler.runcall(run, 30, "joint", "current")
stats = pstats.Stats(profiler)
rows = []
for (filename, line, name), (
    primitive,
    calls,
    self_time,
    cumulative,
    callers,
) in stats.stats.items():
    if "toytree/infer" in filename:
        rows.append(
            dict(
                file=filename.split("toytree/infer/", 1)[1],
                line=line,
                function=name,
                calls=calls,
                self_seconds=self_time,
                cumulative_seconds=cumulative,
            )
        )
rows.sort(key=lambda r: r["cumulative_seconds"], reverse=True)
Path(__file__).with_name("profile.json").write_text(
    json.dumps(dict(fit=result, functions=rows), indent=2) + "\n"
)
print(json.dumps(rows[:12], indent=2))
