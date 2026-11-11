# Bounded mixture-state prototype (not adopted)

A fixed 32-MiB block workspace retains category forward states and computes
posterior-weighted derivatives before moving to the next pattern block. This
avoids the second forward pass used when whole-alignment category caches exceed
the existing cap. Constant-rate and uncompiled calls retain the original path.

After reverse-BLAS integration, one warm-up and three alternating complete-search
pairs show 2.31% lower median runtime for 100-tip GTR+gamma and 4.76% for 300 tips.
All twelve measured results completed, had generating-topology RF zero, and
passed independent NumPy likelihood checks. The gain is modest; this is not yet
adopted. Peak-memory measurements are still needed. Evaluation counters count
actual per-block forward/reverse work rather than whole-category passes.

Thirty tests compare blocks of one, seven, and all patterns against NumPy on
balanced, ladder, star, unary, and singleton trees, with gamma/invariant mixtures,
changed frequencies and kappa, model/rate derivatives, unknown sites, and stems.
They pass without tolerance changes. An initial singleton test supplied integer
lengths to a private floating-point kernel; the test input was corrected.
