# Development-only kernel experiment

2026-10-12. Rechecked with a fresh isolated Numba cache, two warm-ups and
five alternating measured local runs, one thread and CPU 2. Numerical checks
passed, but speed differences are small and variable; gradient workloads show
no consistent benefit. **Not adopted.** See raw observations and summary.json.

BLAS handles both adaptive and scaled forward transforms, preserving partial
restart. Compared to current production pruning.
