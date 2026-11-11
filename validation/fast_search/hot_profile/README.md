# Warm profile after hot point and compiled verification-cache integration

Uses the already warmed, source-bound `complete_hot_cache/.numba-cache` with
unchanged production source. Profiling runs separately from measured timings.
Do not compare its absolute time directly with the matched benchmark medians.

The 500-tip HKY run takes 11.93 seconds under Python profiling. Local refinement
accounts for 3.34 seconds over 2,982 alternatives. Forward pruning accounts for
2.47 seconds over 157 calls; reverse pruning accounts for 1.84 seconds over
54 calls. The two joint fits total 5.40 seconds inclusive, including their
verification; those nested costs must not be added to pruning costs.

This motivates experiments that reduce joint-optimization work while retaining
the original solver and independent final checks. Small arithmetic substitutions
alone have yielded mostly minor or inconsistent improvements. A branch-coordinate
warm start and an alternating branch/model warm start are development-only
experiments; neither has changed production optimization tolerances.
