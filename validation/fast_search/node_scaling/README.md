# Rejected: resuming adaptive scaling above fragile parents

The prototype resumes unscaled pruning after a locally normalized parent whenever
all positive outputs again exceed the conservative underflow bound. Nine
independent shape/length tests pass, including reverse gradients. The paired
measurements in `summary.json` show no benefit: forward evaluations are about
3–6% slower across the five primary subsets. Gradient timings also regress,
substantially in one GTR case. This prototype is not integrated. The production
fallback remains unchanged; no tolerance was relaxed.
