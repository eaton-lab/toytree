# Coordinate optimizer rounding-floor study

The direct fixed-model prototype sometimes repeatedly halved a Newton step when
objective differences were below floating-point resolution. This study permits
such a step only within eight machine epsilons of the current mean objective,
with a descent direction and a strictly smaller absolute score. Independent
full-tree verification tolerances are unchanged.

`reference.py` freezes the previous kernel. `pilot.py` alternates three warmed
runs of the two kernels on the stored 30-, 100-, and 300-tip, 2,000-site HKY
fixtures. All numerical work is single threaded. Median times (seconds):

| Tips | Previous kernel | Rounding-floor rule |
| --- | ---: | ---: |
| 30 | 0.2205 | 0.1791 |
| 100 | 1.1356 | 0.6630 |
| 300 | 5.4453 | 2.8392 |

At 300 tips the number of scalar evaluations fell from 54,614 to 16,101;
both fits took nine sweeps. These are prototype timings, not production or
complete-search timings. `pilot.json` contains all runs.

`coverage.py` tests 72 cases: balanced/unbalanced trees, 8/30 tips, six reversible
models, and constant/invariant-plus-variable/discrete-gamma site rates, including
partial and fully unknown observations. All prototype and current fits passed
verification; the largest log-likelihood difference was 7.831e-8. Inputs and
topology remained unchanged. `coverage.json` retains individual outcomes.

Fresh-process measurements in `memory-*.json` used approximately 441 MiB for the
prototype and 374 MiB for the existing fitter at 300 tips, including warmed
compiler/runtime storage. The directional cache trades memory for speed.

The subsequently integrated opt-in public backend is measured separately in
[`../coordinate_backend`](../coordinate_backend). It uses a stricter sweep
stopping threshold and reuses the public fitter's prepared context.
