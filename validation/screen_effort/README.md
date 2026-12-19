# Measure and cap scalar screening effort

**Not adopted.** Instrumented screening records scalar-evaluation counts per coordinate. Additional prototypes cap scalar Newton iterations at two or four rather than forty. Backtracking and checks on accepted moves remain, but such caps can change which moves the heuristic screen rejects. They are not mathematical rejection bounds.

Five alternating paired measured repetitions after two warm-ups, single-threaded
BLAS, with all other acceleration options identical. Timings cover the public
search call and its checks, excluding external rescoring. No timing runs overlapped
regressions or another benchmark.

- woodmouse: cap2 0.145618 s, cap4 0.146237 s, reference 0.144108 s.
- laurasiatherian: cap2 0.796312 s, cap4 0.822879 s, reference 0.790433 s.

These results do not demonstrate a worthwhile whole-search improvement. The
prototypes were therefore not retained, without making a claim that their altered
optimization trajectories are equivalent on arbitrary data.

`python -m validation.screen_effort.check` independently rescores all 20 warm-start
and 30 iteration-cap endpoints using frozen NumPy pruning, at absolute tolerance
1e-7, and checks paired topology, proposal/refit counts and termination. All pass.
The benchmark scripts reproduce each study independently. No new phangorn timing
or production regression result is claimed for these rejected experiments.

The separate instrumented run recorded 1,549 scalar evaluations across 72
woodmouse candidates and 4,152 across 170 mammal candidates (five coordinates
each). Median evaluations per coordinate were four in both. The caps did not
improve complete-search timing. `profile_search.py` saves a fresh cumulative
profile: directional message construction remained partly NumPy despite the
compiled NNI backend. This led to the separately validated optimization in
`../nni_message_accumulation`. Profile timings are nested and include overhead.
