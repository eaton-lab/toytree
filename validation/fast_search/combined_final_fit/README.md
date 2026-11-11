# Combined final joint fit

The fast joint search previously certified a fixed-model fit before immediately
running a joint fit on the same candidate. The private callback now performs the
joint fit at that boundary and returns its fully verified result. The standard
search and standalone fixed-model search retain their existing paths.

Three alternating measured pairs after warm-up, single-threaded on CPU 2:

| Case | Previous median (s) | Combined median (s) | Reduction |
| --- | ---: | ---: | ---: |
| 100 HKY, seed 17 | 2.004135 | 1.876066 | 6.39% |
| 500 HKY, seed 17 | 13.351934 | 13.017331 | 2.51% |
| 100 GTR+Gamma, seed 17 | 12.390512 | 11.463865 | 7.48% |

All 18 measured searches completed with RF distance zero to their generating
topologies. Independent NumPy likelihood checks passed; paired final likelihoods
differed by at most 1.87e-9. Full refits decreased from three to two. These are
paired prototype timings, not new phangorn parity measurements. The archived
source identifies the benchmark snapshot; production adds callback guards.

Integration retains fit certification, independent score checks, exact refit
accounting, and checkpoint recovery on exceptions, wrong scores, or failed
certificates. A changed model triggers a new topology scan. Tests cover limited
budgets and restoration of omitted sites. No public API or tolerance changed.

Parity remains unmet; no public documentation has been updated.
