# Vector pruning and bounded mixture: matched primary panel

Development-only acceptance record. Public documentation remains on hold.

All 12 predeclared 100/300/500-tip workloads completed one full warm-up and five
alternating measured pairs. Each repetition ran in a fresh process with one BLAS
thread and CPU affinity 2. The source archive and compiler cache are bound to
`implementation.json`. Phangorn version 2.12.1 was recorded by each R run.

| Workload | ToyTree median (s) | phangorn median (s) | Ratio |
| --- | ---: | ---: | ---: |
| hky85-100-17 | 2.086 | 1.794 | 1.163 |
| hky85-100-29 | 2.149 | 1.545 | 1.391 |
| gtr-100-17 | 7.996 | 9.663 | 0.827 |
| gtr-100-29 | 7.625 | 10.209 | 0.747 |
| hky85-300-17 | 6.234 | 4.465 | 1.396 |
| hky85-300-29 | 6.178 | 4.250 | 1.454 |
| gtr-300-17 | 26.878 | 27.026 | 0.995 |
| gtr-300-29 | 28.659 | 28.041 | 1.022 |
| hky85-500-17 | 10.412 | 7.560 | 1.377 |
| hky85-500-29 | 10.089 | 7.353 | 1.372 |
| gtr-500-17 | 49.415 | 54.905 | 0.900 |
| gtr-500-29 | 56.106 | 43.290 | 1.296 |

The geometric-mean ratio is **1.13444**; the maximum is **1.45364**. Both pass
the predeclared limits (1.20 and 1.50). All 120 measured outputs completed and
passed independent NumPy likelihood rescoring. Every result has RF 0 to its
generating tree. ToyTree has no lower likelihood outside the existing tolerance.

These results apply to the explicit compiled fast policy in `complete_worker.py`,
including compatible NNI batching and the coordinate branch solver. They are
not measurements of the default NumPy route or cold-start compilation latency.
Warm-up timings are retained separately. No convergence tolerances were relaxed.

The previous full panel had geometric mean 1.32090 and maximum 1.59280.
The new matched panel, rather than cross-run absolute times, supplies the
acceptance evidence. The standard-route timings were not repeated: missing
standard results remain explicit in `checked-summary.json`. `matched-gates.json`
checks the complete fast/phangorn panel separately.

The primary gates and subsequent empirical/long-alignment and 24-case recovery
audits all pass. The combined scoped acceptance is recorded in
`../parity-acceptance.json`; the per-panel checker deliberately does not certify
those separate controls on its own.
