# Refreshed phase profile after retained transforms, mixture scales, and BLAS reverse

Development profiling, not a paired runtime benchmark. `toytree500-warm` uses the
same source-bound cache as `toytree500`; the first profile compiled two additional
signatures during search and must not be treated as a warm profile. The warm
profile reports 5.54 seconds in 2,982 local refinements, 2.46 in forward pruning,
and 1.78 in reverse pruning. Python profiling overhead affects other phases.

The separately instrumented phangorn 2.12.1 run reports 2.105 inclusive seconds
in 2,982 optimQuartet calls, including part of 1.035 seconds in pml.quartet.
It reports 1.683 seconds in 188 pml.fit calls. These nested figures must not be
summed. Both programs inspect the same number of alternatives on this input.

A development-only cycle counter (`../local_phases/`) attributes approximately
37% of sampled compiled local work to flank preparation, 6% to spectral
projection, and 57% to coordinate optimization. Instrumentation spans a small
constant/gamma sample, not the full primary panel. Positive-state fallback
counters (`../point_counts/`) are zero on those examples, ruling out repeated
fallback derivative matrices as the explanation there.
