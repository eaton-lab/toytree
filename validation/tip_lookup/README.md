# Terminal-state lookup experiments (not adopted)

These prototypes replace repeated multiplication of terminal DNA indicator
vectors with 16-state lookup tables. `candidate.py` changes forward pruning;
`combined.py` also changes terminal branch derivatives in reverse pruning.
Ambiguous symbols remain indicator sets. Neither prototype is used in production.

Five alternating measured pairs after two warm-up pairs use compiled evaluation,
coordinate fitting, screening, compatible batching, and first-verified joint fits.
Single-threaded public-search timings exclude reading and external rescoring.
No other benchmark or tests ran concurrently. `summary.json` records the medians:
forward lookup was about 1.5% slower on woodmouse and essentially unchanged on
mammals; combined lookup was also essentially unchanged. These differences do not
demonstrate a benefit. Avoid interpreting small timing differences as precise
regression estimates.

All 40 endpoints were independently rescored with frozen NumPy pruning by
`check.py`, agreeing within 1e-7 log-likelihood units and matching paired topology,
proposal/refit counts, stopping reasons, and verification flags. No production
change, regression-suite run, or fresh phangorn comparison is claimed for these
rejected prototypes. The subsequent adaptive-pruning-scale study investigates a
different calculation and must not be attributed to these lookups.

Run `benchmark.py`, `combined_benchmark.py`, and `check.py` as Python modules from
the repository root, with OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, and MKL_NUM_THREADS
set to 1. The timing drivers compare prototypes with the currently installed
production forward/reverse functions; production has since acquired adaptive
scaling. Use the saved `reference.py` functions to reproduce the original baseline.
Raw results preserve the original before-adaptive-scaling comparison.
