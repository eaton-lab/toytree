# Unadopted local-kernel experiment

The paired microbenchmark retains independent local likelihood checks. See
`summary.json` and `check_and_time.json`. Fused multiply-add alone gives approximately one percent gain, insufficient to
justify changing floating-point contraction behavior. No other fast-math flags
were enabled.
