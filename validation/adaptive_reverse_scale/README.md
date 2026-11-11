# Adaptive reverse-message scaling experiment (not adopted)

The prototype conditionally normalizes prefix, suffix, and outside messages only
when their maximum is below 1e-32. It retains normalization of each focal context.
Unlike the adopted forward optimization, this experimental reverse prototype does
not yet have a conservative fragile-value fallback and is not production-ready.
It was evaluated first for speed and rejected before further development.

Five alternating measured pairs after two warm-up pairs use all current optional
acceleration, including adaptive forward scaling and first-verified joint starts.
Both kernels are compiled; timings cover the public search call, excluding external
verification. Numerical libraries use one thread and no timing jobs ran concurrently.
Woodmouse medians are 0.16883 versus 0.16878 seconds (unchanged); mammal medians are
0.88468 versus 0.90768 seconds (prototype slower). These measurements do not
justify adding numerical complexity or a new production path.

All 20 empirical endpoints pass frozen NumPy rescoring within 1e-7; paired topology,
proposal/refit counts, stopping reasons, and verification flags agree. This small
check is not an extreme-value validation of the prototype. No full regression
run or fresh phangorn comparison is claimed. Production reverse pruning is unchanged.

`reference.py` preserves the original kernel, `candidate.py` the experiment,
`benchmark.py` the timing driver, and `check.py` the endpoint checks. Run the drivers
as modules from the repository root with BLAS/OMP/MKL thread counts set to one.
