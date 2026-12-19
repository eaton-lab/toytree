# Reverse-pruning sensitivity aggregation

The accepted kernel aggregates each edge sensitivity with a BLAS matrix product,
then contracts it with the transition derivative. It preserves outside-message
normalization and restarts the scalar reference when reciprocal weighting or the
final branch score is nonfinite. No new dependency or optimizer tolerance is used.

`complete.json` records one warm-up and three alternating measured pairs per
workload with single-threaded libraries, CPU affinity, and a fresh Numba cache.
`source-manifest.json` identifies the measured production baseline and prototype.
All 24 measured searches completed, recovered the generating topology, and passed
independent NumPy likelihood checks. See `summary.json` for paired medians.
These gains do not establish phangorn parity. Peak memory was not measured here.

Integration keeps the scalar reverse implementation for boundary fallback and
selects the new module in the optional compiled workspace. Large balanced, ladder,
and star tests cover constant, gamma, invariant, and changed-model gradients.

Integrated regression run: 3,562 passed, one pre-existing skip and the unrelated
time-tree public-doc assertion deselected; four expected warnings. Tests used
a fresh cache. Subsequent formatting changed no behavior.
