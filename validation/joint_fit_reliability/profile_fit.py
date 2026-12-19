"""Profile a representative fit; use call counts, not these times as benchmarks."""

import cProfile
import json
import pstats
import sys

import study

implementation = sys.argv[1]
profiler = cProfile.Profile()
row = profiler.runcall(
    study.worker,
    dict(task="benchmark", n=30, wrong=False, implementation=implementation),
)
stats = pstats.Stats(profiler)
records = []
for (file, line, function), (
    primitive,
    total,
    self_time,
    cumulative,
    _,
) in stats.stats.items():
    if "/toytree/infer/" in file or function == "adaptive_derivative":
        records.append(
            dict(
                file=file,
                line=line,
                function=function,
                primitive_calls=primitive,
                total_calls=total,
                self_seconds=self_time,
                cumulative_seconds=cumulative,
            )
        )
records.sort(key=lambda r: r["cumulative_seconds"], reverse=True)
(study.BASE / f"profile-{implementation}.json").write_text(
    json.dumps(dict(result=row, functions=records), indent=2)
)
