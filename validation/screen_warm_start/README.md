# Reuse screened branch lengths as a local optimizer start

**Not adopted.** The isolated prototype starts checked local fitting at the screened lengths only when their independently evaluated score is at least the original score. It retains all subsequent derivative, optimality and full-tree checks. It mutates the disposable local start only inside this experiment; it is not production code.

Five alternating paired measured repetitions after two warm-ups, single-threaded
BLAS, with all other acceleration options identical. Timings cover the public
search call and its checks, excluding external rescoring. No timing runs overlapped
regressions or another benchmark.

- woodmouse: compiled 0.144788 s, reference 0.144105 s.
- laurasiatherian: compiled 0.773495 s, reference 0.784403 s.

These results do not demonstrate a worthwhile whole-search improvement. The
prototypes were therefore not retained, without making a claim that their altered
optimization trajectories are equivalent on arbitrary data.

`python -m validation.screen_effort.check` independently rescores all 20 warm-start
and 30 iteration-cap endpoints using frozen NumPy pruning, at absolute tolerance
1e-7, and checks paired topology, proposal/refit counts and termination. All pass.
The benchmark scripts reproduce each study independently. No new phangorn timing
or production regression result is claimed for these rejected experiments.
