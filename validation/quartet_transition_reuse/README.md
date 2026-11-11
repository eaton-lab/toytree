# Quartet transition reuse: rejected prototype

The current screening sweep recomputes all five transition matrices before each
coordinate update. This prototype computes them once, then replaces only the
matrix for the previously changed edge. It preserves coordinate order, scalar
optimization, transition validation, and whole-tree acceptance checks. No
production code changed.

Five alternating measured pairs follow two warm-ups with one BLAS thread and the
compiled pruning/NNI/coordinate backends, screening, compatible batching, and
first-verified joint fits enabled. Timings exclude external endpoint verification.

| Dataset | Current sweep | Reuse prototype |
| --- | ---: | ---: |
| Woodmouse | 0.13668 s | 0.13701 s |
| Mammals | 0.74773 s | 0.77737 s |

The prototype provides no benefit and is not adopted. Reduced arithmetic alone
does not establish faster execution; this experiment does not isolate the exact
compiler or allocation cause of the slowdown. Instrumented work is recorded
separately. No fresh phangorn timings were run in this study: comparator numbers
in `sweep-summary.json` are the saved adaptive-pruning study, not contemporaneous
measurements.

All 20 new endpoints passed independent frozen-NumPy rescoring within absolute
1e-7, with matching paired topology, proposal count, and stopping metadata. Six
saved phangorn endpoints were also rechecked. The kernel study passed 702
point/sweep comparisons across six nucleotide models and constant, invariant,
and gamma rate mixtures. Those include unchanged scalar-point controls; sweep
length tolerances are 1e-10 and statuses match. Ruff passed. Full regressions and
documentation builds were not rerun for this rejected validation-only prototype.

## Release-source comparison

The inspected source is the official phangorn 2.12.1 source release, matching the
installed R package, downloaded from
https://cran.r-project.org/src/contrib/phangorn_2.12.1.tar.gz .
In `src/ml.c`, `optQrtt` (line 797) visits five coordinates, prepares edge factors,
calls `fs3`, and updates directional likelihoods via `updateLLQ`. `fs3` (line 603)
uses a bounded iterative scalar update with step reduction. This supports
investigating reuse of directional calculations across ToyTree's sweep; it does
not establish that looser optimization is necessary or biologically less accurate.

ToyTree's current `factors` rebuilds transformed component contributions and
flanks for every coordinate. A subsequent experiment should cache those
contributions and update only dependencies of the changed edge, preserving
normalization and multiplication order. That is broader than the small matrix
reuse tested here and has not yet been validated or benchmarked.

Reproduce sequentially with single-thread environment settings:

```text
python -m validation.quartet_transition_reuse.check_kernels
python -m validation.quartet_transition_reuse.benchmark
python -m validation.quartet_transition_reuse.check
```
